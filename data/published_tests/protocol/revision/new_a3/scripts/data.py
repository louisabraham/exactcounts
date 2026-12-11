PAPERS={}; ROWS=[]
def paper(rank,field,status,ntests='',nwith='',note='',**kw):
    PAPERS[rank]=dict(field=field,status=status,ntests=ntests,nwith=nwith,note=note,**kw)
def add(rank,fam,test,method,counts,p,ds,notes='',**kw):
    d=dict(rank=rank,test_family=fam,test_reported=test,method_reported=method,counts=counts,reported_p=p,data_source=ds,notes=notes)
    d.update(kw); ROWS.append(d)
def size(rank,fam,test,method,k,r,n,ntests=1,avail='not stated',**kw):
    d=dict(rank=rank,test_family=fam,test_report=None,test_reported=test,method_reported=method,counts='',reported_p='',counts_public='false',
           k_paper=str(k),r_paper=str(r),n_paper=str(n),n_tests_same_size=str(ntests),data_availability=avail)
    del d['test_report']; d.update(kw); ROWS.append(d)

# ---- 611
Q="Chi-square statistic was used to compare categorical measures across groups."
paper(611,"medical education","counts",4,3,"Table 2: study participants (N=303) vs school data (N=1441); layout of the tests is an interpretation; region test not recorded (in-state/out-of-state vs regions)",software="not stated",quote=Q,qloc="methods|table footnote")
add(611,"contingency_2xk","Chi-square, sex (female, male) study participants vs IUSM students","asymptotic",[[187,110],[677,784]],"<0.0001","table 2, exact",
    "rows: study participants (total column) / IUSM; columns: female, male; non-binary (1) and prefer not to say (5) not in the IUSM column, dropped; the IUSM students include the participants")
add(611,"contingency_2xk","Chi-square, race (Caucasian, Black, Asian, NHPI) study participants vs IUSM students","asymptotic",[[230,10,49,1],[896,94,223,0]],"0.03","table 2, exact",
    "rows: participants / IUSM; columns: Caucasian, Black, Asian, NHPI; American Indian (0, --) and Other (10, --) dropped; race allows more than one answer; IUSM column sums to 1213 of 1441; layout of the paper test not clear")
add(611,"contingency_2xk","Chi-square, ethnicity (Hispanic, not Hispanic) study participants vs IUSM students","asymptotic",[[16,272],[166,1275]],"0.003","table 2, exact",
    "rows: participants / IUSM; columns: Hispanic, not Hispanic; prefer not to say (14) dropped")
# ---- 612
paper(612,"veterinary medicine (PET imaging)","not_counts",0,0,"kinetic models; no test on counts")
# ---- 613
Q="Fisher's exact test was performed for the variables of morphologic findings."
paper(613,"radiology","counts",15,9,"Table 1 is an image (read); 6 more Fisher tests have degenerate tables (one column empty: margin, fistula, invasion, metastasis, ascites, seeding), not recorded",software="PASW Statistics 17.0.2",quote=Q,qloc="methods")
for name,a,b,p in [("contour (round, lobulated)",[11,5],[30,26],"N.S."),("surface (regular, irregular)",[16,0],[50,6],"N.S."),
    ("growth pattern (endoluminal, exophytic or mixed)",[0,16],[17,39],"0.016"),("enhancement pattern (homogeneous, heterogeneous)",[15,1],[29,27],"0.003"),
    ("enhancement degree (good, moderate or poor)",[4,12],[15,41],"N.S."),("intralesional low attenuation (yes, no)",[1,15],[17,39],"0.024"),
    ("hemorrhage (yes, no)",[0,16],[1,55],"N.S."),("calcification (yes, no)",[1,15],[4,52],"N.S."),("surface dimple (yes, no)",[1,15],[8,48],"N.S.")]:
    single="yes, no" in name
    add(613,"contingency_2xk",f"Fisher's exact test, {name}, gastric schwannoma vs GIST","exact",[a,b],p,
        "table 1 (image), derived: n minus yes" if single else "table 1 (image), exact","rows: schwannoma (n=16) / GIST (n=56)"+("; N.S. = p > 0.05 per the table footnote" if p=="N.S." else ""),
        reported_significant="false" if p=="N.S." else "")
# ---- 614
paper(614,"neuroscience (fibromyalgia fMRI)","no_counts",1,0,"chi-square on gender named for baseline; only 'no significant differences', data in Additional file 1; sizes row",software="SPSS 19.0")
size(614,"contingency_2xk","Chi square test, gender fibromyalgia vs healthy controls (baseline)","asymptotic",2,2,39,software_reported="SPSS 19.0",
     method_quote="T-test and Chi square tests were conducted to compare the baseline characteristics of participants between groups.",method_quote_location="methods")
# ---- 615
paper(615,"medicine (meta-analysis)","not_counts",0,0,"meta-analysis; chi-square only as heterogeneity test")
# ---- 616
Q="Associations between serologic or cellular responses with binary clinical data were analyzed using Fisher’s exact test and with continuous clinical variables using the Mann–Whitney test."
paper(616,"medicine (haematology, vaccine immunology)","counts","~25",17,"text: response rates HC vs CLL (5 tests); Table 5: binary characteristics by NAb status (12 tests); T cell rates and figure tests without counts not recorded",software="R 4.0.5 and GraphPad Prism 9.0",quote=Q,qloc="methods")
add(616,"contingency_2xk","Fisher's exact test, anti-S IgG seroconversion healthy controls vs CLL","exact",[[30,0],[65,30]],"<0.001","text, derived: all controls responded; CLL 65 of 95","rows: controls (n=30) / CLL (n=95); columns: responder, non-responder")
add(616,"contingency_2xk","Fisher's exact test, anti-RBD IgG seroconversion healthy controls vs CLL","exact",[[30,0],[51,44]],"<0.001","text, derived: all controls responded; CLL 51 of 95","rows: controls / CLL")
add(616,"contingency_2xk","Fisher's exact test, D614G NAb response healthy controls vs CLL","exact",[[29,1],[40,55]],"<0.001","rebuilt: controls 97% of 30; CLL 40/95 printed","rows: controls / CLL",reconstruction_note="controls: 97% of 30 = 29")
add(616,"contingency_2xk","Fisher's exact test, Delta NAb response healthy controls vs CLL","exact",[[28,2],[35,58]],"<0.001","rebuilt: controls 93% of 30; CLL 35/93 printed","rows: controls / CLL",reconstruction_note="controls: 93% of 30 = 28")
add(616,"contingency_2xk","Fisher's exact test, ACE2/RBD blockade healthy controls vs CLL","exact",[[30,0],[28,67]],"<0.001","text, derived: all controls; CLL 28/95","rows: controls / CLL")
for lab,col,a,b,p in [("age >=65 years","D614G",[11,4],[10,5],"1"),("sex male","D614G",[5,10],[9,6],"0.3"),("Rai stage III-IV","D614G",[0,15],[4,11],"0.1"),
    ("IVIg therapy","D614G",[0,15],[4,11],"0.1"),("absolute lymphocyte count >=5","D614G",[11,4],[15,0],"0.1"),("beta2-microglobulin >2.4 mg/L","D614G",[0,15],[6,6],"0.003"),
    ("age >=65 years","Delta",[9,4],[12,5],"1"),("sex male","Delta",[3,10],[11,6],"0.03"),("Rai stage III-IV","Delta",[0,13],[4,13],"0.1"),
    ("IVIg therapy","Delta",[0,13],[4,13],"0.1"),("absolute lymphocyte count >=5","Delta",[10,3],[16,1],"0.3"),("beta2-microglobulin >2.4 mg/L","Delta",[0,13],[6,8],"0.02")]:
    add(616,"contingency_2xk",f"Fisher's exact test, {lab}, {col} NAb+ vs NAb- (treatment-naive BNT162b2 CLL)","exact",[a,b],p,"table 5, derived: n minus yes",
        f"rows: NAb+ / NAb- ({col}); columns: yes, no; test name from the methods (binary clinical data)")
# ---- 617
Q="Results of appropriate statistical test (Pearson Chi square test, Fisher’s exact test, and continuity correction test) were evaluated to examine whether a difference exists between categorical variables."
paper(617,"ophthalmology","counts",2,2,"Table 5: BCVA worsening by sex at 12 and 30 months",software="not stated",quote=Q,qloc="methods")
add(617,"contingency_2xk","Chi-square with continuity correction, BCVA worsening vs halting at 12 months, male vs female","asymptotic",[[9,74],[17,42]],"0.012","table 5, exact",
    "rows: male / female; columns: worsening, halting; Yates continuity correction; statistic printed as c2",reported_statistic="X2=6.293",
    method_quote=Q+"|(a) It is the result of the continuity correction test.",method_quote_location="methods|table footnote")
add(617,"contingency_2xk","Fisher exact test, BCVA worsening vs halting at 30 months, male vs female","exact",[[2,14],[4,3]],"0.045","table 5, exact",
    "rows: male / female; columns: worsening, halting",method_quote=Q+"|(b) It is the result of the Fisher exact test.",method_quote_location="methods|table footnote")
# ---- 618
paper(618,"radiation oncology","no_counts","~5",0,"Fisher's exact test named for categorical factors vs toxicity (4 of 33 patients); no result printed; number of factors tested not stated, no sizes rows")
# ---- 619
paper(619,"chemistry (crystallography)","not_counts",0,0,"crystal structure report")
# ---- 620
Q="Characteristics of colonic neoplasia such as the size, location, pathology, and laboratory findings were compared using t-tests for continuous variables and chi-square tests for categorical variables."
paper(620,"gastroenterology","counts",6,6,"Table 1, three risk groups",software="R 3.1.2 and SAS 9.2",quote=Q,qloc="methods")
add(620,"contingency_2xk","Chi-square, male sex across normal, low-risk, high-risk groups","asymptotic",[[379,768,276],[195,282,74]],"<0.0001","table 1, derived: n minus male","rows: male / female; columns: normal (574), low-risk (1050), high-risk (350)")
add(620,"contingency_2xk","Chi-square, 2 or more adenomas, low-risk vs high-risk group","asymptotic",[[279,771],[293,57]],"<0.0001","table 1, derived: n minus yes","rows: low-risk / high-risk; columns: yes, no; normal group printed '-' (no adenoma by definition), not in the table; the paper test can include it")
add(620,"contingency_rxc","Chi-square, age group (40-59, 60-69, >=70) across three risk groups","asymptotic",[[475,86,13],[753,241,56],[210,112,28]],"<0.0001","table 1, exact","rows: normal / low-risk / high-risk; columns: age groups")
add(620,"contingency_2xk","Chi-square, adenoma location (right only, left only, both), low-risk vs high-risk","asymptotic",[[475,466,109],[67,83,200]],"<0.0001","table 1, exact","rows: low-risk / high-risk; normal group '-' not in the table")
add(620,"contingency_2xk","Chi-square, current smoking across three risk groups","asymptotic",[[71,175,74],[503,875,276]],"0.002","table 1, derived: n minus yes","rows: smoker / not; columns: normal, low-risk, high-risk")
add(620,"contingency_2xk","Chi-square, family history of colorectal cancer across three risk groups","asymptotic",[[20,46,13],[554,1004,337]],"0.648","table 1, derived: n minus yes","rows: yes / no; columns: normal, low-risk, high-risk")
# ---- 621
paper(621,"immunology (giant cell arteritis)","not_counts",0,0,"t tests and Mann-Whitney on continuous lab measures only")
# ---- 622
paper(622,"chemistry (crystallography)","not_counts",0,0,"crystal structure report")
# ---- 623
paper(623,"veterinary medicine (anaesthesia)","counts_no_result",1,0,"chi-square on type of surgery by group named in methods; 6 elective / 6 emergency per group printed in text; no result printed; sizes row (3 types named)")
size(623,"contingency_rxc","Chi-square test, type of surgery (elective, emergency, spayed cesarean section) across etomidate, alfaxalone, propofol groups; result not printed","asymptotic",3,3,36,software_reported="Stata 18",
     method_quote="The number of bitches in each type of surgery (elective, emergency, and spayed cesarean section) was analyzed using the Chi-square test with Pearson’s correlation coefficient.",method_quote_location="methods")
# ---- 624
Q="Between-group differences in demographic data and baseline characteristics were analyzed using Mann–Whitney nonparametric tests, χ2 tests, or unpaired t-tests."
paper(624,"ophthalmology","counts",4,2,"Table 1: sex and race; chi-square named for goblet cell density and meibomian gland expression, no result printed",quote=Q+"|bχ2 test.",qloc="methods|table footnote")
add(624,"contingency_2xk","χ2 test, sex (women, men) Systane Balance vs saline","asymptotic",[[18,7],[15,9]],"0.478","table 1, exact","rows: SYSB (n=25) / saline (n=24)")
add(624,"contingency_2xk","χ2 test, race (White, Hispanic) Systane Balance vs saline","asymptotic",[[18,7],[13,11]],"0.196","table 1, exact","rows: SYSB / saline")
# ---- 625
Q="Demographic characteristics of the asthma and control groups were compared using chi-squared tests for categorical variables and independent t-tests for continuous variables, with data presented as numbers (%) or mean ± standard deviation, respectively."
paper(625,"respiratory medicine (genetic epidemiology)","counts",19,19,"Table 1 (17 tests, case vs control) and Table 2 (sex and asthma by PRS quartile)",quote=Q+"|a Categorical variables are expressed as numbers (percent) and were analyzed using the Chi-square test",qloc="methods|table footnote")
add(625,"contingency_2xk","Chi-square, sex (female, male) asthma cases vs controls","asymptotic",[[2076,1176],[4136,2368]],"0.8118","table 1, exact","rows: cases (n=3252) / controls (n=6504)")
add(625,"contingency_2xk","Chi-square, smoking (no, yes) asthma cases vs controls","asymptotic",[[2528,723],[5212,1277]],"0.0002","table 1, exact","rows: cases / controls; cells sum to 3251 and 6489 (missing values), as printed")
add(625,"contingency_2xk","Chi-square, drug use (no, yes) asthma cases vs controls","asymptotic",[[1237,2015],[5749,755]],"< 0.0001","table 1, exact","rows: cases / controls")
for lab,a,b in [("biologics",64,5),("oral steroids",617,682),("inhaled steroids",1283,45),("montelukast",1184,48),("atopic dermatitis",144,0),("allergic rhinitis",1385,0),
    ("chronic rhinitis",107,21),("urticaria",290,182),("hypertension",1401,1970),("diabetes mellitus",944,1596),("dyslipidemia",1270,1716),("CAD",667,700),
    ("congestive heart failure",217,186),("COPD",519,142)]:
    add(625,"contingency_2xk",f"Chi-square, {lab} (yes, no) asthma cases vs controls","asymptotic",[[a,3252-a],[b,6504-b]],"< 0.0001","table 1, derived: n minus yes","rows: cases / controls; columns: yes, no")
add(625,"contingency_2xk","Chi-square, sex (female, male) across PRS quartiles Q1-Q4","asymptotic",[[1573,1539,1544,1556],[869,896,895,884]],"0.8095","table 2, exact","rows: female / male; columns: Q1-Q4")
add(625,"contingency_2xk","Chi-square, asthma (yes, no) across PRS quartiles Q1-Q4","asymptotic",[[716,754,874,908],[1726,1681,1565,1532]],"< 0.0001","table 2, derived: quartile n minus asthma",
    "rows: asthma / no asthma; columns: Q1-Q4; the asthma row has no footnote mark; test taken from footnote a (categorical variables)")
# ---- 626
Q="Chi-squared tests were used for categorical variables and are reported with a two-sided significance level of 0.05."
paper(626,"health services research (Medicare survey)","no_counts",48,0,"survey-weighted MCBS data: printed n are unweighted, % are weighted; Tables 1-2 (24 tests each); sizes rows",quote=Q,qloc="methods")
size(626,"contingency_2xk","Chi-squared tests on survey-weighted data, binary characteristics ADRD vs non-ADRD (Table 1, 21 tests) and TM vs MA (Table 2, 21 tests)","asymptotic",2,2,13770,ntests=42,method_quote=Q,method_quote_location="methods")
size(626,"contingency_2xk","Chi-squared tests on survey-weighted data, age group (3 levels) ADRD vs non-ADRD and TM vs MA","asymptotic",3,2,13770,ntests=2,method_quote=Q,method_quote_location="methods")
size(626,"contingency_2xk","Chi-squared tests on survey-weighted data, race/ethnicity and region (4 levels) ADRD vs non-ADRD and TM vs MA","asymptotic",4,2,13770,ntests=4,method_quote=Q,method_quote_location="methods")
# ---- 627
paper(627,"plant biology (chromatin, Arabidopsis)","no_counts","~10",0,"Fisher exact tests (R) for overlaps of binding sites and gene sets; counts and p-values in Supplementary Table S3; no sizes rows (sizes not in the text)")
# ---- 628
Q="The Chi-squared test was used to compare the categorical variables, and logistic regression analysis was used to determine the association between the two conditions and eGFR stages."
paper(628,"ophthalmology / nephrology","counts","~16",11,"Table 1 urban (2) and rural (3), Table 4 (6); rural insulin row has two p-values (0.054, <0.001), not recorded; Table 5 p per AMD row (0, 0, 0.045, 0.162), layout not clear, not recorded",software="SPSS 21.0",quote=Q,qloc="methods")
add(628,"contingency_2xk","Chi-squared test, gender (male, female) urban: no or mild DR vs moderate to proliferative DR","asymptotic",[[472,443],[33,10]],"0.001","table 1, exact","rows: no DR + mild DR (n=915) / moderate NPDR + severe NPDR + PDR (n=43)")
add(628,"contingency_2xk","Chi-squared test, insulin use (yes, no) urban: no or mild DR vs moderate to proliferative DR","asymptotic",[[36,702],[7,34]],"0.005","table 1, exact","rows: no/mild DR / moderate+ DR; cells sum to 738 and 41, not 915 and 43 (as printed)")
add(628,"contingency_2xk","Chi-squared test, gender (male, female) rural: no DR vs mild/moderate NPDR vs severe NPDR/PDR","asymptotic",[[470,49,20],[598,37,16]],"<0.001","table 1, exact","rows: male / female; columns: no DR (1068), mild+moderate (86), severe+PDR (36)")
add(628,"contingency_2xk","Chi-squared test, nephropathy (yes, no) rural: three DR groups","asymptotic",[[11,0,0],[1057,86,36]],"<0.001","table 1, exact","rows: yes / no; columns: three DR groups; printed p looks not consistent with the counts")
add(628,"contingency_2xk","Chi-squared test, neuropathy (yes, no) rural: three DR groups","asymptotic",[[17,1,0],[1051,85,36]],"<0.001","table 1, exact","rows: yes / no; columns: three DR groups; p <0.001 printed on both rows; printed p looks not consistent with the counts")
add(628,"contingency_2xk","Chi-squared test, gender (male, female) no to mild CKD vs moderate to severe CKD","asymptotic",[[1944,2290],[166,391]],"<0.05","table 4, exact","rows: eGFR >60 (n=4234) / eGFR <60 (n=557)")
add(628,"contingency_2xk","Chi-squared test, smoking (never, past, current) no to mild vs moderate to severe CKD","asymptotic",[[3703,102,429],[507,9,41]],"0.052","table 4, exact","rows: CKD groups")
add(628,"contingency_2xk","Chi-squared test, hypertension (yes, no) no to mild vs moderate to severe CKD","asymptotic",[[823,3411],[135,422]],"0.008","table 4, derived: n minus yes","rows: CKD groups")
add(628,"contingency_2xk","Chi-squared test, alcohol (never, occasional, regular, heavy) no to mild vs moderate to severe CKD","asymptotic",[[3679,426,97,32],[493,51,9,4]],"0.665","table 4, exact","rows: CKD groups")
add(628,"contingency_2xk","Chi-squared test, family history of diabetes (yes, no) no to mild vs moderate to severe CKD","asymptotic",[[838,3396],[84,473]],"0.008","table 4, derived: n minus yes","rows: CKD groups")
add(628,"contingency_2xk","Chi-squared test, BMI category (normal, lean, overweight, obese) no to mild vs moderate to severe CKD","asymptotic",[[1845,1124,936,329],[225,178,110,44]],"0.052","table 4, exact","rows: CKD groups")
# ---- 629
Q="Comparisons of population demographics were performed with one-way ANOVA (analysis of variance) models and the χ2 test."
paper(629,"audiology (paediatric)","counts","~25",5,"Table 1: 5 chi-square tests CI vs HA; Table 3 compares SDQ prevalence with norm percentages (test not named), not recorded",software="IBM SPSS Statistics 25.0.0.1",quote=Q,qloc="methods")
add(629,"contingency_2xk","χ2 test, sex (male, female) cochlear implant vs hearing aid users","asymptotic",[[54,50],[119,89]],"0.38","table 1, exact","rows: CI (n=104) / HA (n=208); HA percentages printed 75% / 25% do not match 119 / 89 of 208")
add(629,"contingency_2xk","χ2 test, side of amplification (unilateral, bilateral) CI vs HA","asymptotic",[[13,91],[61,147]],"0.10","table 1, exact","rows: CI / HA")
add(629,"contingency_2xk","χ2 test, modality (unimodal, bimodal) CI vs HA","asymptotic",[[89,15],[193,15]],"< 0.01","table 1, exact","rows: CI / HA")
add(629,"contingency_2xk","χ2 test, additional needs (yes, no) CI vs HA","asymptotic",[[18,86],[90,118]],"< 0.01","table 1, exact","rows: CI / HA")
add(629,"contingency_2xk","χ2 test, type of education (mainstream, special, other) CI vs HA","asymptotic",[[52,45,7],[150,18,40]],"< 0.01","table 1, exact","rows: CI / HA")
# ---- 630
Q="Fisher's exact test was used for comparison between groups for dichotomous variables, Mantel‐Haenszel chi square for ordered categorical variables, and the Mann‐Whitney U‐test for continuous variables."
paper(630,"otology (vestibular, older adults)","counts",19,12,"Table 1, no BPPV (n=40) vs BPPV (n=15); 6 Mantel-Haenszel trend tests on ordered categories not recorded (not in the test list); vHIT row garbled, not recorded",software="SAS 9.4",
      quote=Q+"|Note: P values based on Fisher's exact test for dichotomous variables and Mantel‐Haenszel chi square‐test for continuous variables.",qloc="methods|table footnote")
for lab,a,b,p,nt in [("sex (women, men)",[38,2],[14,1],"1.0",""),("dizziness every day vs every week",[26,14],[8,7],".4",""),
    ("dizziness when lying down in bed (yes, no)",[9,31],[8,7],".07","derived"),("dizziness when turning in bed (yes, no)",[7,33],[9,5],".002","derived14"),
    ("dizziness when lying down and/or turning (yes, no)",[12,28],[10,5],".03","derived"),("unsteadiness when walking (yes, no)",[33,7],[11,4],".5","derived"),
    ("dizziness resulting in stopping activities (yes, no)",[24,16],[10,5],".8","derived"),("spontaneous nystagmus (yes, no)",[3,37],[1,14],"1.0","derived"),
    ("pathological head shake test (yes, no)",[3,37],[2,13],".6","derived"),("saccadic smooth pursuits (yes, no)",[20,20],[8,7],"1.0","derived"),
    ("subjective visual vertical (normal, >= 3)",[35,5],[11,2],"1.0",""),("subjective visual horizontal (normal, >= 3)",[34,6],[11,2],"1.0","")]:
    ds="table 1, exact" if nt=="" else "table 1, derived: n minus yes"
    note="rows: no BPPV (n=40) / BPPV (n=15)"
    if nt=="derived14": note="rows: no BPPV / BPPV; BPPV 9 (64%) gives a denominator of 14, used for the 'no' count"; ds="table 1, derived: 14 minus yes (denominator from %)"
    add(630,"contingency_2xk",f"Fisher's exact test, {lab}, no BPPV vs BPPV","exact",[a,b],p,ds,note)
# ---- 631
paper(631,"parasitology (reptiles)","not_counts",0,0,"chi-square only as part of a multiple correspondence analysis (inertia per dimension)")
# ---- 632
Q="The association between miR-22 expression and clinical characteristics in breast cancer were analyzed using Chi-square test."
paper(632,"oncology (breast cancer, miRNA)","counts",6,6,"Table I, low vs high miR-22",software="SPSS 18.0",quote=Q,qloc="methods")
for lab,a,b,p in [("age (<55, >=55)",[16,17],[15,24],"0.476"),("tumor size (<=3, >3 cm)",[23,10],[22,17],"0.330"),("differentiation (well-moderate, poor)",[10,23],[24,15],"0.010"),
    ("lymph node metastasis (no, yes)",[9,24],[24,15],"0.005"),("distant metastasis (no, yes)",[23,10],[35,4],"0.040"),("clinical stage (I-II, III-IV)",[7,26],[23,16],"0.002")]:
    add(632,"contingency_2xk",f"Chi-square test, {lab}, low vs high miR-22 expression","asymptotic",[a,b],p,"table I, exact","rows: low miR-22 (n=33) / high miR-22 (n=39)")
# ---- 634
Q="Initially, unadjusted Chi-square tests/Fisher’s exact tests were conducted to examine changes in employee-reported patient, coworker, and/or community member concerns about the TFWP from pre- to postimplementation."
paper(634,"public health (tobacco control)","counts",11,11,"Table 1, pre vs post employee surveys (independent cross-sections), test per cell not stated",software="SAS 9.4",quote=Q+"|Note: Analyses in the table represent unadjusted analyses from Chi-square tests/Fisher’s exact.",qloc="methods|table footnote")
for grp,lab,a,na,b,nb,p in [("all employees","patient-related",128,452,99,363,".741"),("all employees","coworker-related",85,452,49,363,".042"),("all employees","community-related",27,452,22,363,".959"),
    ("centers with leadership concern","patient-related",110,296,67,255,".006"),("centers with leadership concern","coworker-related",78,296,41,255,".004"),("centers with leadership concern","community-related",25,296,16,255,".333"),
    ("centers without leadership concern","patient-related",18,156,32,108,"<.001"),("centers without leadership concern","coworker-related",7,156,8,108,".314"),("centers without leadership concern","community-related",2,156,6,108,".067"),
    ("centers with cessation services","coworker-related",37,257,24,158,".825"),("centers without cessation services","coworker-related",48,195,25,205,".001")]:
    add(634,"contingency_2xk",f"Chi-square or Fisher's exact test, {lab} concerns pre vs post implementation, {grp}","unspecified",[[a,na-a],[b,nb-b]],p,"table 1, derived: n minus yes",
        f"rows: pre (n={na}) / post (n={nb}); columns: concern yes, no; test per cell not stated")
# ---- 635
paper(635,"atmospheric science (remote sensing)","not_counts",0,0,"neural networks; no test on counts")
# ---- 633
paper(633,"gerontology (psychology)","not_counts",0,0,"chi-square only as SEM / factor model fit and invariance tests")
# ---- 636
paper(636,"oncology (bioinformatics, miRNA)","not_counts",0,0,"Wilcoxon and t tests on expression only")
# ---- 637
paper(637,"stem cell biology (organoids)","no_counts",2,0,"chi-square tests of lineage bias in single-cell clusters; counts and results in Supplementary Figures S16-S17; no sizes rows")
# ---- 638
Q="The influence of current gout attack status (yes/no) was tested by two-sample t-tests for continuous variables and chi-square test for categorical variables."
paper(638,"rheumatology (health outcomes)","counts",42,40,"Table 2: each category level tested as yes/no, gout attack (n=29) vs no attack (n=226); febuxostat new vs continuing users printed twice with the same p (recorded once)",software="not stated",
      quote=Q+"|cDifference between gout attack and no gout attack assessed by two-sample t-test for continuous variables and chi-square test for categorical variables",qloc="methods|table footnote")
blocks=[("age group",29,222,[("18-49 years",8,60,"0.949"),("50-64 years",16,131,"0.693"),(">=65 years",5,31,"0.636")]),
 ("sex",29,223,[("male",21,199,"0.010")]),
 ("race",29,221,[("White",25,202,"0.363"),("Black",3,14,"0.420"),("Asian",0,3,"0.528"),("American Indian",1,3,"0.399"),("other race",0,3,"0.528")]),
 ("employment",29,226,[("full-time",20,178,"0.233"),("part-time",2,11,"0.640"),("retired",2,26,"0.455"),("homemaker, unemployed, other",5,14,"0.033")]),
 ("occupational activities",25,216,[("mostly sitting",9,96,"0.420"),("stand, walk, little lifting",8,86,"0.448"),("light lifting, climbing stairs",6,20,"0.025"),("heavy work or carrying",2,14,"0.773")]),
 ("education",29,222,[("high school or less",4,36,"0.737"),("<4 years college",10,76,"0.979"),(">=4 year degree",15,110,"0.826")]),
 ("febuxostat use",26,190,[("new users (<=60 days) vs continuing",3,4,"0.011")]),
 ("concomitant gout medication",29,226,[("any concomitant gout medication",19,124,"0.277"),("colchicine",16,112,"0.569"),("NSAID",7,23,"0.028"),("corticosteroid",0,6,"0.375"),("opioid",0,1,"0.720")]),
 ("comorbidities",29,223,[("high blood pressure",20,138,"0.458"),("back pain",7,52,"0.922"),("diabetes",7,47,"0.705"),("kidney disease",4,24,"0.625"),("osteoarthritis",3,21,"0.873")]),
 ("number of non-gout conditions",29,223,[("0 conditions",2,44,"0.092"),("1-2 conditions",21,129,"0.133"),("3-4 conditions",4,36,"0.745"),("5+ conditions",2,14,"0.898")]),
 ("BMI group",29,223,[("underweight",1,1,"0.087"),("normal weight",2,14,"0.898"),("overweight",9,83,"0.515"),("obese 30-34.9",9,62,"0.716"),("severely obese",8,63,"0.940")])]
for blk,n1,n2,items in blocks:
    for lab,a,b,p in items:
        add(638,"contingency_2xk",f"Chi-square test, {lab} (yes, no), current gout attack vs no attack","asymptotic",[[a,n1-a],[b,n2-b]],p,"table 2, derived: group n minus yes",
            f"rows: gout attack (n={n1}) / no attack (n={n2}) for {blk}; one level against the others"+("; more than one category allowed" if blk in ("race","employment","comorbidities","concomitant gout medication") else ""))
# ---- 639
paper(639,"dentistry (orthodontics)","not_counts",0,0,"KS only as normality test; regression")
# ---- 640
paper(640,"sports medicine","not_counts",0,0,"Mann-Whitney effect sizes on continuous biomarkers")
# ---- 641
paper(641,"occupational health (psychometrics)","not_counts",0,0,"Mann-Whitney on questionnaire subscale scores; no test on counts")
# ---- 642
Q="Group comparisons were performed using the Fisher’s exact test for categorical variables and the non-parametric Kruskal–Wallis test for continue variables."
paper(642,"infectious diseases (HIV immunology)","counts",8,8,"Table 1, four groups (n=40, 58, 26, 30); some % suggest a denominator of 57 in the HIV-uninfected group (fever, hepatitis B); group n used",software="R 3.3.1 and Stata 14",
      quote=Q+"|bComparisons for proportions were performed by Fisher exact test.",qloc="methods|table footnote")
for lab,ys,ns,p in [("female gender",[24,46,19,19],[40,58,26,30],"0.162b"),("pregnant (of women)",[3,7,0,3],[24,46,19,19],"0.348b"),("fever last 24 h",[5,3,4,1],[40,58,26,30],"0.246b"),
    ("intestinal complaint last week",[12,15,4,2],[40,58,26,30],"0.067b"),("hepatitis B",[5,2,2,3],[40,58,26,30],"0.400b"),("syphilis",[3,4,0,1],[40,58,26,30],"0.481b"),
    ("malaria",[2,0,1,0],[40,58,26,30],"0.242b"),("intestinal infection",[6,11,2,3],[40,58,26,30],"0.552b")]:
    add(642,"contingency_2xk",f"Fisher exact test, {lab} across primary HIV, HIV-uninfected, chronic HIV naive, chronic HIV on ART","exact",[ys,[n-y for y,n in zip(ys,ns)]],p.rstrip("b"),"table 1, derived: group n minus yes",
        "rows: yes / no; columns: primary HIV, uninfected, CHI-naive, CHI-ART"+("; denominators are the women of each group" if "pregnant" in lab else ""))
# ---- 643
Q="Comparisons of categorical values were carried out by the chi-squared test."
paper(643,"cardiology (hypertension)","counts",7,7,"Table 1: sex and smoking across 3 groups; 5 drug rows dipper vs non-dipper",software="SPSS 21.0",quote=Q,qloc="methods")
add(643,"contingency_2xk","Chi-squared test, men across control, dipper, non-dipper groups","asymptotic",[[12,12,11],[18,18,19]],"0.954","table 1, derived: n minus men","rows: men / women; columns: control, dipper, non-dipper (n=30 each)")
add(643,"contingency_2xk","Chi-squared test, smokers across control, dipper, non-dipper groups","asymptotic",[[10,7,8],[20,23,22]],"0.679","table 1, derived: n minus smokers","rows: smokers / non-smokers; columns: three groups")
for lab,a,b,p in [("ACE inhibitor use",14,12,"0.602"),("ARB use",7,10,"0.390"),("beta-blocker use",6,10,"0.243"),("Ca-channel blocker use",8,8,"1.000"),("diuretic use",13,12,"0.793")]:
    add(643,"contingency_2xk",f"Chi-squared test, {lab}, dipper vs non-dipper","asymptotic",[[a,30-a],[b,30-b]],p,"table 1, derived: n minus users","rows: dipper / non-dipper (n=30 each); columns: yes, no")
# ---- 644
Q="The Fisher's exact test was used to analyze the correlation between parameters."
paper(644,"oncology (cholangiocarcinoma)","counts",29,29,"Table I: low vs high serum PN (14 tests) and low vs high tissue PN (14 tests); histological types tested one level vs the rest; Table IV serum vs tissue PN",software="SPSS 18.0",quote=Q,qloc="methods")
items=[("age (<=56, >56)",[24,18],[10,16],"0.146",[22,10],[16,18],"0.087"),("sex (female, male)",[14,28],[8,18],"1.000",[13,19],[8,26],"0.188"),
 ("well-differentiated type vs other types",[10,32],[15,11],"0.009",[9,23],[15,19],"0.208"),("moderately-differentiated type vs other types",[1,41],[2,24],"0.553",[0,32],[3,31],"0.239"),
 ("poorly-differentiated type vs other types",[1,41],[0,26],"1.000",[0,32],[1,33],"1.000"),("papillary type vs other types",[30,12],[9,17],"0.005",[23,9],[15,19],"0.027"),
 ("soft tissue/hilar invasion (absence, presence)",[17,25],[6,20],"0.190",[12,20],[11,23],"0.797"),("lymph node metastasis (absence, presence)",[31,11],[17,9],"0.585",[25,7],[21,13],"0.185"),
 ("vascular invasion (absence, presence)",[36,6],[21,5],"0.737",[28,4],[27,7],"0.513"),("alanine transaminase (<=40, >40)",[17,23],[12,14],"0.804",[15,15],[14,20],"0.616"),
 ("aspartate transaminase (<=40, >40)",[20,20],[8,18],"0.137",[13,17],[15,19],"1.000"),("albumin (<=4.5, >4.5)",[36,4],[24,2],"1.000",[27,3],[31,3],"1.000"),
 ("globulin (<=3.5, >3.5)",[14,26],[9,17],"1.000",[6,24],[10,24],"0.564"),("prothrombin time (<=13, >13)",[31,9],[13,13],"0.032",[22,8],[21,13],"0.426")]
for lab,sl,sh,sp,tl,th,tp in items:
    ds="table I, derived: group total minus level" if "type" in lab else "table I, exact"
    add(644,"contingency_2xk",f"Fisher's exact test, {lab}, low vs high serum periostin","exact",[sl,sh],sp,ds,"rows: low serum PN (<=94) / high serum PN (>94)")
for lab,sl,sh,sp,tl,th,tp in items:
    ds="table I, derived: group total minus level" if "type" in lab else "table I, exact"
    add(644,"contingency_2xk",f"Fisher's exact test, {lab}, low vs high tissue periostin","exact",[tl,th],tp,ds,"rows: low tissue PN (IHC <=4) / high tissue PN (>4)")
add(644,"contingency_2xk","Fisher's exact test, tissue PN (high, low) by serum PN (low, high)","exact",[[14,26],[20,6]],"0.001","table IV, exact","rows: low serum PN (n=40) / high serum PN (n=26); columns: tissue high, tissue low",
    method_quote="Using the Fisher's exact test, patients with high serum PN also frequently exhibited high tissue PN (P=0.001) (Table IV).",method_quote_location="results text")
# ---- 645
Q="Groups were compared using the chi-squares test for categorical variables and the Mann–Whitney U test or Kruskal–Wallis test for quantitative variables."
paper(645,"cardio-oncology","counts","~16",8,"Table 1, high vs low sACR (8 tests); Table 4 univariate p for cardiotoxicity (method not clear, cardiotoxicity-negative counts not printed), not recorded",software="SPSS 24",quote=Q,qloc="methods")
for lab,a,b,p,ds,nt in [("gender (male, female)",[39,255],[120,111],"<0.001","table 1, exact",""),
    ("diagnosis (breast, lymphoma, sarcoma, others)",[195,67,17,15],[67,128,18,18],"<0.001","table 1, exact",""),
    ("chemotherapy regimen (AC, CAF, CHOP, IMA, ABVD, others)",[185,9,36,14,25,25],[66,2,83,14,33,33],"<0.001","table 1, exact","high sACR column sums to 294; low sums to 231"),
    ("BMI (<25, >=25)",[107,187],[90,141],"0.59","table 1, exact",""),
    ("hemoglobin (<12.7, >=12.7)",[116,178],[108,123],"0.11","rebuilt: low sACR >=12.7 printed as 12.3 (53.2%); 231 - 108 = 123","low sACR cell printed '12.3 (53.2%)'; read as 123"),
    ("cardiovascular disease (yes, no)",[50,244],[38,193],"0.91","table 1, exact",""),
    ("albumin (<4.09, >=4.09)",[101,193],[150,81],"<0.001","table 1, exact",""),
    ("creatinine (<0.7, >=0.7)",[249,45],[37,194],"<0.001","table 1, exact","")]:
    add(645,"contingency_2xk",f"Chi-squares test, {lab}, high vs low sACR","asymptotic",[a,b],p,ds,"rows: high sACR (n=294) / low sACR (n=231)"+("; "+nt if nt else ""),
        reconstruction_note="typo 12.3 read as 123 (sums to 231 and 53.2%)" if ds.startswith("rebuilt") else "")
# ---- 646
paper(646,"neuroscience (haptic perception)","not_counts",0,0,"Mann-Whitney on continuous psychophysical measures")
# ---- 647
paper(647,"cardiology (hypertension, observational)","no_counts","~10",0,"chi-square named for BP control rates among subgroups; no result of these tests printed (only P vs baseline for BP reductions); no sizes rows (subgroups and sizes not stated)",software="SAS 9.2")
# ---- 648
paper(648,"entomology (aphid host adaptation)","no_counts","~10",0,"chi-square / Fisher for GO enrichment of DEGs; counts and p not in the text; no sizes rows")
# ---- 649
Q="For nominal data, frequencies were calculated, and chi-square test or Fisher’s exact test was used for comparison."
paper(649,"rheumatology (systemic sclerosis, pain)","counts","~16",8,"tables print x/y counts without p; p-values in the results text; hand pain vs 'other patients' tests (3) not recorded (counts of other patients not printed); HADS / MFHW 'correlated' with chronification stage (3) not recorded (test can be Jonckheere-Terpstra)",software="IBM SPSS Statistics",quote=Q,qloc="methods")
add(649,"contingency_2xk","Chi-square or Fisher's exact test, active digital ulcers, established vs mild SSc","unspecified",[[12,53],[1,28]],"0.006","table 1 counts, p from results text; derived: y minus x","rows: established (n=65) / mild (n=29)",
    method_quote=Q+"|Disease manifestations associated with pain such as active and previous digital ulcers (18.5% vs. 3.4%, p = 0.006, and 40.0% vs. 17.2%, p < 0.001, respectively)",method_quote_location="methods|results text")
add(649,"contingency_2xk","Chi-square or Fisher's exact test, previous digital ulcers, established vs mild SSc","unspecified",[[26,39],[5,24]],"< 0.001","table 1 counts, p from results text; derived: y minus x","rows: established / mild; the printed p looks small for 40.0% vs 17.2%")
add(649,"contingency_2xk","Chi-square or Fisher's exact test, joint contractures, established vs mild SSc","unspecified",[[33,31],[4,18]],"0.002","table 1 counts, p from results text; derived: y minus x","rows: established (n=64 with data) / mild (n=22 with data)")
add(649,"contingency_2xk","Chi-square or Fisher's exact test, subcutaneous calcinosis of the hands, established vs mild SSc","unspecified",[[9,41],[1,27]],"0.008","table 1 counts, p from results text; derived: y minus x","rows: established (50 with data) / mild (28 with data)")
add(649,"contingency_2xk","Chi-square or Fisher's exact test, hand as main pain, very early vs mild vs established","unspecified",[[6,12,32],[16,17,33]],"0.150","table 2 counts, p from results text; derived: y minus x","rows: hand main pain yes / no; columns: very early (22), mild (29), established (65)")
add(649,"contingency_2xk","Chi-square or Fisher's exact test, low back as main pain, very early vs mild vs established","unspecified",[[6,5,8],[16,24,57]],"0.196","table 2 counts, p from results text; derived: y minus x","rows: yes / no; columns: very early (22), mild (29), established (65)")
add(649,"contingency_2xk","Chi-square or Fisher's exact test, low back pain overall, very early vs mild vs established","unspecified",[[15,12,19],[9,17,46]],"0.010","table 2 counts, p from results text; derived: y minus x","rows: yes / no; columns: very early (24), mild (29), established (65)")
add(649,"contingency_2xk","Chi-square or Fisher's exact test, low back as main pain by pain chronification stage I-III","unspecified",[[4,7,8],[36,45,15]],"0.024","table 4 counts, p from results text; derived: y minus x","rows: yes / no; columns: MPSS stage I (40), II (52), III (23); test can also be an ordinal test across stages")
# ---- 650
Q="Categorical data were represented as n (%) and analyzed using chi-square testing."
paper(650,"anaesthesiology","counts",9,9,"Table 3: 4 tests across 4 groups (n=25 each) and 5 pairwise comparisons for respiratory depression read from the marks (L0 vs L1.0 has two zero rows, not recorded)",software="SPSS 26.0",quote=Q,qloc="methods")
for lab,ys,p in [("respiratory depression",[0,7,0,1],"0.001"),("upper airway obstruction",[6,4,7,2],"0.296"),("hypotension",[8,12,9,10],"0.689"),("myoclonus",[0,0,1,1],"1")]:
    add(650,"contingency_2xk",f"Chi-square, {lab} across lidocaine groups L0, L0.5, L1.0, L1.5","asymptotic",[ys,[25-y for y in ys]],p,"table 3, exact","rows: yes / no; columns: L0, L0.5, L1.0, L1.5 (n=25 each)")
for a,b,ya,yb,p,sig in [("L0","L0.5",0,7,"<0.05 (mark)","true"),("L0.5","L1.0",7,0,"<0.05 (mark)","true"),("L0.5","L1.5",7,1,"n.s. (no mark)","false"),("L0","L1.5",0,1,"n.s. (no mark)","false"),("L1.0","L1.5",0,1,"n.s. (no mark)","false")]:
    add(650,"contingency_2xk",f"Chi-square (pairwise, from table marks), respiratory depression {a} vs {b}","asymptotic",[[ya,25-ya],[yb,25-yb]],p,"table 3, exact",
        f"rows: {a} / {b}; columns: yes, no; pairwise significance read from the marks of Table 3; pairwise test not named",reported_significant=sig,
        method_quote=Q+"|“■” represents the group had significant difference with group L0.5 (p<0.05).",method_quote_location="methods|table footnote")
# ---- 651
paper(651,"organisational psychology","not_counts",0,0,"chi-square only as CFA / SEM fit and difference tests")
# ---- 652
paper(652,"biomaterials (cartilage cells)","not_counts",0,0,"Mann-Whitney on continuous lab measures")
# ---- 653
Q="Categorical variables were presented as counts and proportions, and compared by Chi-square test or Fisher’s exact test."
paper(653,"infectious diseases (COVID-19)","counts",23,23,"Table 1, discharged (n=170) vs died (n=31); article also has a meta-analysis part; some rows print row % instead of column %",software="SPSS 26.0 and R 4.3.0",quote=Q,qloc="methods")
for lab,a,b,p in [("gender male",102,27,"0.004"),("dry cough",139,26,"0.779"),("expectoration",118,20,"0.589"),("fever",106,18,"0.651"),("polypnea",73,17,"0.221"),("poor appetite",66,9,"0.300"),
    ("fatigue",69,10,"0.382"),("stuffiness",37,3,"0.121"),("myalgia",19,2,"0.748"),("dyspnea",17,3,"1.000"),("headache",7,1,"1.000"),("hypertension",67,18,"0.053"),
    ("diabetes mellitus",40,7,"0.909"),("coronary disease",35,6,"0.875"),("cancer",11,4,"0.257"),("COPD",10,3,"0.428"),("severity severe vs mild to moderate",118,16,"0.053"),
    ("nasal cannula",142,6,"<0.001"),("high-flow oxygen",8,12,"<0.001"),("invasive mechanical ventilation",3,21,"<0.001"),("mask oxygen",10,5,"0.061"),
    ("antibiotics",88,19,"0.328"),("systemic steroid",51,13,"0.190")]:
    add(653,"contingency_2xk",f"Chi-square test or Fisher's exact test, {lab} (yes, no), discharged vs died","unspecified",[[a,170-a],[b,31-b]],p,"table 1, derived: group n minus yes","rows: discharge (n=170) / died (n=31)")
# ---- 654
Q="We used Chi-square to test the difference in treatment success across the 2-year period."
paper(654,"infectious diseases (tuberculosis)","counts",1,1,"treatment success 2020 vs 2021; other analyses are Poisson regression",software="Stata 15.0",quote=Q,qloc="methods")
add(654,"contingency_2xk","Chi-square test, treatment success 2020 vs 2021","asymptotic",[[422,138],[557,117]],"0.002","text (abstract and results), derived: n minus successes","rows: 2020 (n=560) / 2021 (n=674); columns: success, no success")
# ---- 655
paper(655,"geriatrics (trial protocol)","not_research",0,0,"study protocol; chi-square only in planned analyses")
# ---- 656
Q="As appropriate, comparisons between the AD and CN groups were performed using a one-way ANOVA test or the chi-squared test of independence."
paper(656,"neurology (Alzheimer's disease screening)","counts",12,12,"Table 3, AD (n=384) vs CN (n=512); the paper calls the copy circle and copy hands tests unreliable (low error rates)",software="R 4.2.1",
      quote=Q+"|The dependence between each variable and the diagnosis was assessed with a Chi-square test.",qloc="methods|table header")
for lab,a,b,p in [("gender (male, female)",[218,166],[242,270],"0.0060"),("family history of dementia (no, yes)",[205,179],[256,256],"0.3493"),
    ("clock circle (failure, success)",[13,371],[4,508],"0.0099"),("clock symmetry",[177,207],[61,451],"<0.0001"),("clock numbers",[114,270],[36,476],"<0.0001"),
    ("clock hands",[79,305],[6,506],"<0.0001"),("clock time",[240,144],[68,444],"<0.0001"),("copy circle",[7,377],[1,511],"0.0275"),("copy symmetry",[95,289],[33,479],"<0.0001"),
    ("copy numbers",[42,342],[6,506],"<0.0001"),("copy hands",[30,354],[0,512],"<0.0001"),("copy time",[107,277],[30,482],"<0.0001")]:
    add(656,"contingency_2xk",f"Chi-square test, {lab}, Alzheimer's disease vs cognitively normal","asymptotic",[a,b],p,"table 3, exact","rows: AD (n=384) / CN (n=512)"+("; columns: failure, success" if "clock" in lab or "copy" in lab else ""))
# ---- 657
paper(657,"dentistry (endodontics)","not_counts",0,0,"ANOVA on fracture loads; KS as normality test")
# ---- 658
Q="Comparisons of binary data were performed with the chi-square test or Fisher’s exact test according to sample size."
paper(658,"hepatology (MAFLD)","counts",6,3,"Table 1, simple steatosis (n=72) vs steatohepatitis (n=57): 3 binary tests recorded; alcohol (4 levels, p=0.46), activity and fibrosis grades (p<0.0001) are not binary and the test is not stated, not recorded",software="Stata 16",quote=Q,qloc="methods")
add(658,"contingency_2xk","Chi-square test or Fisher's exact test, sex (male, female), simple steatosis vs steatohepatitis","unspecified",[[39,33],[27,30]],"0.48","table 1, exact","rows: simple steatosis / steatohepatitis")
add(658,"contingency_2xk","Chi-square test or Fisher's exact test, diabetes, simple steatosis vs steatohepatitis","unspecified",[[7,65],[23,34]],"< 0.0001","table 1, derived: n minus yes","rows: simple steatosis (72) / steatohepatitis (57)")
add(658,"contingency_2xk","Chi-square test or Fisher's exact test, metabolic syndrome, simple steatosis vs steatohepatitis","unspecified",[[44,28],[45,12]],"0.03","table 1, derived: n minus yes","rows: simple steatosis / steatohepatitis")
# ---- 659
Q="When analyzed by the Chi-Square test, the distributions of MYO18A and FBXW7 mutations are significantly different in these two groups of patients (p = 0.002 and 0.019) ( Supplementary Table 1 )."
paper(659,"oncology (colorectal cancer genomics)","no_counts",2,0,"chi-square on MYO18A and FBXW7 mutation by recurrence (26 recurrent, 52 disease-free); counts in Supplementary Table 1; sizes rows",quote=Q,qloc="results text")
size(659,"contingency_2xk","Chi-Square test, MYO18A and FBXW7 mutation (yes, no), recurrent vs disease-free stage III CRC","asymptotic",2,2,78,ntests=2,method_quote=Q,method_quote_location="results text")
# ---- 660
Q="The chi-square test or the Fisher exact probability test was used to evaluate categoric variables, and the Student t test was used to evaluate continuous variables."
paper(660,"oncology (hepatocellular carcinoma)","counts",17,17,"Table 2 (TNM stage, two p printed: 0.006 and 0.022; 0.006 recorded for the count table), Table 3 (13 tests), Table 4 (3 tests)",software="SPSS 13.0",quote=Q,qloc="methods")
add(660,"contingency_2xk","Chi-square or Fisher exact test, TMPRSS4 positive vs negative by TNM stage (I-II, III)","unspecified",[[105,247],[23,23]],"0.006","table 2, exact","rows: TNM I-II (352) / III (46); columns: positive, negative; second p 0.022 printed under the negative / mean columns, layout not clear")
for lab,a,b,p in [("gender (male, female)",[107,21],[241,29],"0.111"),("age (<=50, >50)",[58,70],[138,132],"0.280"),("HBsAg (positive, negative)",[103,25],[223,47],"0.607"),
    ("AFP (<=20, >20)",[46,82],[96,174],"0.941"),("ALT (<=75, >75)",[117,11],[243,27],"0.656"),("GGT (<=50, >50)",[54,74],[110,160],"0.784"),("cirrhosis (yes, no)",[108,20],[216,54],"0.295"),
    ("tumor size (<=5, >5 cm)",[63,65],[166,104],"0.021"),("tumor number (single, multiple)",[98,30],[221,49],"0.217"),("tumor capsule (yes, no)",[68,60],[165,105],"0.131"),
    ("vascular invasion (yes, no)",[41,87],[60,210],"0.043"),("tumor differentiation (I-II, III-IV)",[83,45],[178,92],"0.832"),("recurrence (no, yes)",[57,71],[157,113],"0.011")]:
    add(660,"contingency_2xk",f"Chi-square or Fisher exact test, {lab}, TMPRSS4 positive vs negative","unspecified",[a,b],p,"table 3, exact","rows: positive (n=128) / negative (n=270)")
add(660,"contingency_2xk","Chi-square or Fisher exact test, age <=50 among recurrent patients, TMPRSS4 positive vs negative","unspecified",[[33,38],[54,59]],"0.775","table 4, derived: n minus age <=50","rows: positive (n=71) / negative (n=113)")
add(660,"contingency_2xk","Chi-square or Fisher exact test, early vs late recurrence, TMPRSS4 positive vs negative","unspecified",[[46,25],[32,81]],"<0.001","table 4, exact","rows: positive / negative")
add(660,"contingency_2xk","Chi-square or Fisher exact test, recurrence site (intrahepatic, extrahepatic), TMPRSS4 positive vs negative","unspecified",[[57,14],[103,10]],"0.033","table 4, exact","rows: positive / negative")
# ---- 661
Q="Chi-squared tests compared differences in categorical variables, while Student’s t test compared differences in continuous variables."
paper(661,"paediatric oncology (Wilms tumor)","counts",13,13,"Tables 1-2, abandoned (n=62) vs adhered (n=75); denominators with missing data taken from the % or the sums",software="Stata 16.0",quote=Q,qloc="methods")
for lab,a,b,p,ds in [("sex (female, male)",[31,31],[42,33],"0.48","exact"),("B symptoms (yes, no)",[34,28],[42,33],"0.89","d"),("abdominal swelling (yes, no)",[36,26],[53,22],"0.12","d"),
    ("abdominal mass (yes, no)",[11,51],[17,58],"0.48","d"),("hematuria (yes, no)",[8,53],[7,66],"0.52","p"),("tumor site (bilateral, left, right)",[8,25,28],[4,38,31],"0.21","exact"),
    ("diameter > 25 cm (yes, no)",[15,47],[8,67],"0.035","d"),("radiologic risk (low, intermediate, high, undefined)",[0,35,16,10],[1,44,14,16],"0.55","exact"),
    ("tumor stage (1-5)",[1,13,16,21,8],[6,16,31,19,3],"0.055","exact"),("chest metastases (yes, no)",[8,52],[13,62],"0.52","p"),("liver metastases (yes, no)",[18,41],[13,62],"0.073","p")]:
    src={"exact":"table 1, exact","d":"table 1, derived: n minus yes","p":"table 1, derived: denominator from % (n with data) minus yes"}[ds]
    add(661,"contingency_2xk",f"Chi-squared test, {lab}, abandoned vs adhered to treatment","asymptotic",[a,b],p,src,f"rows: abandoned / adhered; row totals {sum(a)} and {sum(b)}")
add(661,"contingency_2xk","Chi-squared test, neoadjuvant response (good, poor), abandoned vs adhered","asymptotic",[[4,9],[46,22]],"0.012","table 2, exact","rows: abandoned (13 assessed) / adhered (68 assessed)")
add(661,"contingency_2xk","Chi-squared test, short-term mortality (yes, no), abandoned vs adhered","asymptotic",[[24,38],[1,74]],"< 0.001","table 2, derived: n minus deaths","rows: abandoned (62) / adhered (75)")
# ---- 662
paper(662,"dentistry (cariology, in vitro)","not_counts",0,0,"Mann-Whitney and GLM on mineral loss (continuous)")
# ---- 663
paper(663,"ecology (species abundance distributions)","not_counts",0,0,"goodness of fit by correlation; chi-square and KS values only in supplementary figures as fit measures of continuous models")
# ---- 664
paper(664,"chemistry (crystallography)","not_counts",0,0,"crystal structure report")
# ---- 665
paper(665,"psychology (methods, simulation)","not_counts",0,0,"Monte Carlo simulation study; no test on counts")
# ---- 666
Q="Proportion differences in categorical variables were evaluated using the Chi-square test."
paper(666,"psychiatry (ADHD, COVID-19 claims data)","counts",21,21,"Table 1, stimulant vs unmedicated; header N 28,011 / 42,258 but the % use 26,735 / 40,282 (sums of the age and race rows); these denominators are used; anxiety % look swapped between the columns",software="SAS 9.4",
      quote=Q+"|Chi-square statistics were computed for the rest of characteristics to evaluate differences in proportions between the stimulant and unmedicated cohorts.",qloc="methods|table footnote")
N1,N2=26735,40282
add(666,"contingency_2xk","Chi-square test, female, stimulant vs unmedicated cohort","asymptotic",[[15842,N1-15842],[21002,N2-21002]],"< 0.001","table 1, derived: denominator from age-group sums (26735, 40282) minus yes","rows: stimulant / unmedicated; the header N (28,011 / 42,258) gives other %; the % match 26,735 / 40,282")
add(666,"contingency_2xk","Chi-square test, age group (18-39, 40-64, 65+), stimulant vs unmedicated","asymptotic",[[18215,7847,673],[29874,9241,1167]],"<0.001","table 1, exact","rows: stimulant / unmedicated")
add(666,"contingency_2xk","Chi-square test, Hispanic, stimulant vs unmedicated","asymptotic",[[1441,N1-1441],[2592,N2-2592]],"< 0.001","table 1, derived: denominator 26735 / 40282 minus yes","rows: stimulant / unmedicated")
add(666,"contingency_2xk","Chi-square test, race (White, Black, Other), stimulant vs unmedicated","asymptotic",[[22826,1566,2343],[31711,5133,3438]],"<0.001","table 1, exact","rows: stimulant / unmedicated")
for lab,a,b,p in [("obesity",5428,9559,"< 0.001"),("cardiovascular condition",5296,8259,"0.03"),("chronic kidney disease",404,825,"< 0.001"),("diabetes",304,619,"< 0.001"),
    ("depression",11430,17675,"< 0.01"),("anxiety",14198,20362,"< 0.001"),("bipolar",2295,5881,"< 0.001"),("tobacco/nicotine use disorder",4075,9198,"< 0.001"),
    ("alcohol use disorder",1565,3415,"< 0.001"),("opioid use disorder",987,2225,"< 0.001"),("cannabis use disorder",916,2861,"< 0.001"),("cocaine use disorder",341,1212,"< 0.001"),
    ("stimulant use disorder",578,1412,"< 0.001"),("ED visit",5073,10583,"< 0.001"),("hospitalization",2019,4077,"< 0.001"),("ICU admission",333,788,"< 0.001"),("death",50,122,"< 0.01")]:
    add(666,"contingency_2xk",f"Chi-square test, {lab}, stimulant vs unmedicated cohort","asymptotic",[[a,N1-a],[b,N2-b]],p,"table 1, derived: denominator 26735 / 40282 minus yes",
        "rows: stimulant / unmedicated"+("; printed % (50.5 / 53.1) fit the other column" if lab=="anxiety" else ""))
# ---- 667
Q="Stratifying by clinical diagnosis, continuous demographic variables were expressed as mean [standard deviation (SD)] and tested by Wilcoxon rank-sum test, while categorical demographic variables were expressed as n (percentage) and tested by Chi-square test."
paper(667,"neurology (metabolomics, cognitive impairment)","counts",6,6,"Table 1: only significance marks; APOE e4 denominators from the % (genotype missing for some); unmarked categorical rows read as not significant",software="R 3.5.1",quote=Q,qloc="methods")
add(667,"contingency_2xk","Chi-square test, APOE e4 carrier, AD vs NCI (brain samples)","asymptotic",[[9,17],[6,43]],"<0.05 (mark)","rebuilt: denominators from % (9 = 34.6% of 26; 6 = 12.2% of 49)","rows: AD / NCI; columns: carrier, non-carrier",reported_significant="true",
    reconstruction_note="AD 9/26, NCI 6/49 from the printed %",method_quote=Q+"|*Chi-square test, P-value < 0.05 comparing AD vs. NCI.",method_quote_location="methods|table footnote")
add(667,"contingency_2xk","Chi-square test, male sex, AD vs NCI (brain samples)","asymptotic",[[4,23],[18,33]],"n.s. (no mark)","table 1, derived: n minus male","rows: AD (27) / NCI (51); no mark read as not significant",reported_significant="false")
add(667,"contingency_2xk","Chi-square test, male sex, MCI/AD vs NCI (serum samples)","asymptotic",[[28,92],[93,353]],"n.s. (no mark)","table 1, derived: n minus male","rows: MCI/AD (120) / NCI (446); no mark read as not significant",reported_significant="false")
add(667,"contingency_2xk","Chi-square test, APOE e4 carrier, MCI/AD vs NCI (serum samples)","asymptotic",[[27,75],[68,308]],"n.s. (no mark)","rebuilt: denominators from % (27 = 26.5% of 102; 68 = 18.1% of 376)","rows: MCI/AD / NCI; no mark read as not significant",reported_significant="false",
    reconstruction_note="denominators from the printed %")
add(667,"contingency_2xk","Chi-square test, male sex, NCI converters vs non-converters (serum)","asymptotic",[[19,71],[74,282]],"n.s. (no mark)","table 1, derived: n minus male","rows: converters (90) / non-converters (356); no mark read as not significant",reported_significant="false")
add(667,"contingency_2xk","Chi-square test, APOE e4 carrier, NCI converters vs non-converters (serum)","asymptotic",[[25,60],[43,247]],"<0.05 (mark)","rebuilt: denominators from % (25 = 29.4% of 85; 43 = 14.8% of 290)","rows: converters / non-converters",reported_significant="true",
    reconstruction_note="denominators from the printed %",method_quote=Q+"|****Chi-square test, P-value < 0.05 comparing NCI (converter) vs. NCI (non-converter.",method_quote_location="methods|table footnote")
# ---- 668
Q="Differences in bean recommendations for adults with T2DM by counseling status were examined using Chi‐square or ANOVA."
paper(668,"nutrition (dietetics survey)","no_counts","~20",0,"only percentages and significance marks; item n can differ from the group n; sizes row for the 7 recommendation items of Table 2 (3 levels x 4 groups); Table 1 education / practice area and Table 3 items not sized (levels not clear)",software="IBM SPSS Statistics 24",quote=Q,qloc="methods")
size(668,"contingency_rxc","Chi-square, frequency of bean recommendations (never/rarely, sometimes, often) across 4 dietitian counseling groups (Table 2 items)","asymptotic",3,4,302,ntests=7,method_quote=Q,method_quote_location="methods")
# ---- 669
paper(669,"oncology (hepatocellular carcinoma, lncRNA)","counts",5,5,"Table 3, low vs high LSINCT5 (n=63 each); the test of Table 3 is not named (methods name only the Mann-Whitney test)",software="SPSS 16.0",
      quote="Statistical results were analyzed by SPSS 16.0 (SPSS, Inc., Chicago, IL, USA) using the Mann-Whitney test.",qloc="methods")
for lab,a,b,p in [("gender (male, female)",[29,34],[36,27],"0.142"),("age (<55, >=55)",[32,31],[28,35],"0.296"),("TNM stage (I-II, III-IV)",[37,26],[22,41],"0.006"),("tumor size (<3, >=3 cm)",[35,28],[18,45],"0.002"),("metastasis (absent, present)",[36,27],[20,43],"0.003")]:
    add(669,"contingency_2xk",f"test not named (methods: Mann-Whitney test), {lab}, low vs high LSINCT5 expression","unspecified",[a,b],p,"table 3, exact","rows: low (n=63) / high (n=63); test not named for this table")
# ---- 670
paper(670,"geriatrics (exercise)","not_counts",0,0,"t tests / Mann-Whitney on continuous measures")
# ---- 671
paper(671,"neuroscience (thalamus, mice)","no_counts","~6",0,"chi-squared tests on behavioural performance (correct trials) in figure legends; trial counts not printed; no sizes rows (n trials not stated)")
# ---- 672
paper(672,"rehabilitation (post-COVID-19 exercise)","no_counts",2,0,"chi-square 'correlation coefficient' for health status and dyspnoea over time (same 37 patients, paired); only % printed; no sizes rows (layout not clear)",software="SPSS 25.0")
# ---- 673
paper(673,"oncology (cell biology)","not_counts",0,0,"t / Mann-Whitney / Kruskal-Wallis on continuous lab data")
# ---- 674
paper(674,"public health nutrition (stunting case-control)","not_counts",0,0,"binary logistic regression only (crude and adjusted OR); no chi-square / Fisher test reported")
# ---- 675
Q="A Chi-squared test, student T-test, or ANOVA was used to compare groups, as appropriate."
paper(675,"endocrinology (primary aldosteronism, NIS database)","counts","~25",14,"Table 1, PA (n=12,850) vs no PA (n=48,421,653); National Inpatient Sample counts (national estimates); age rows each tested one level vs the rest; race rows not recorded (denominators not stated, % do not match the totals); Table 2 event counts garbled, not recorded",software="SPSS 26",quote=Q,qloc="methods")
N1,N2=12850,48421654
for lab,a,b,p,n1 in [("age <55",3322,8936376,"<0.001",12852),("age 55-64",3729,10827343,"<0.001",12852),("age 65-74",3370,13073773,"<0.001",12852),("age 75-84",1974,10798557,"<0.001",12852),("age >85",457,4785605,"<0.001",12852)]:
    add(675,"contingency_2xk",f"Chi-squared test, {lab} vs other ages, PA vs no PA","asymptotic",[[a,n1-a],[b,N2-b]],p,"table 1, derived: sum of age rows minus level",
        "rows: PA / no PA; columns: level, other ages; totals are sums of the age rows (12,852 and 48,421,654); NIS counts can be weighted estimates"+("; '3, 322' printed with a space" if a==3322 else ""))
add(675,"contingency_2xk","Chi-squared test, sex (male, female), PA vs no PA","asymptotic",[[7335,5515],[23367934,25053720]],"<0.001","table 1, exact","rows: PA / no PA; NIS counts can be weighted estimates; the same p is printed on both sex rows")
for lab,a,b,p in [("obesity",3590,10760842,"<0.001"),("dyslipidemia",7005,25360416,"<0.001"),("valvular heart disease",633,2507445,"0.007"),("peripheral vascular disease",1107,5249702,"<0.001"),
    ("chronic kidney disease",5274,13559885,"<0.001"),("coronary artery disease",2830,13661526,"<0.001"),("aortic aneurysm",139,494591,"0.497"),("hypokalemia",5046,4476475,"<0.001")]:
    add(675,"contingency_2xk",f"Chi-squared test, {lab}, PA vs no PA","asymptotic",[[a,N1-a],[b,N2-b]],p,"table 1, derived: group total minus yes","rows: PA (12,850) / no PA (48,421,654 = sum of the sex rows); NIS counts can be weighted estimates")
# ---- 676
Q="The chi-squared test and, when only a few cases were assessed in some categories, Fisher’s factorial test was used for the analyses, with p < 0.05 considered to be statistically significant."
paper(676,"dentistry (oral microbiology, preterm infants)","counts",10,9,"Table 3 and text, preterm (n=24) vs full-term (n=45); Td not detected in any child (degenerate); 'Fisher's factorial test' read as Fisher's exact test",software="Statgraphics",quote=Q,qloc="methods")
add(676,"contingency_2xk","Chi square test, S. mutans present, preterm vs full-term infants","asymptotic",[[1,23],[45,0]],"0.0001","table 3 / text, derived: n minus positive","rows: preterm (24) / full-term (45); table prints < 0.05",
    method_quote="This difference was found to be statistically significant (chi square test-p = 0.0001).",method_quote_location="results text")
add(676,"contingency_2xk","Fisher's factorial test, Lactobacillus spp. present, preterm vs full-term","exact",[[22,2],[44,1]],"0.276","table 3 / text, derived: n minus positive","rows: preterm / full-term",
    method_quote="Fisher’s factorial test indicated a non-significant difference (p = 0.276).",method_quote_location="results text")
add(676,"contingency_2xk","Fisher's factorial test, Actinomyces spp. present, preterm vs full-term","exact",[[18,6],[39,6]],"0.318","table 3 / text, derived: n minus positive","rows: preterm / full-term",
    method_quote="Fisher’s factorial test was used for the statistical evaluation (p = 0.318)",method_quote_location="results text")
add(676,"contingency_2xk","Fisher's factorial test, A. actinomycetemcomitans present, preterm vs full-term","exact",[[20,4],[43,2]],"0.173","table 3 / text, derived: n minus positive","rows: preterm / full-term",
    method_quote="The Fisher’s factorial test (p = 0.173) indicated that the differences between the groups were not significantly different.",method_quote_location="results text")
for lab,a,b in [("P. gingivalis",0,1),("T. forsythia",1,2),("P. micra",1,1),("P. intermedia",0,1),("F. nucleatum",14,24)]:
    add(676,"contingency_2xk",f"Chi-squared or Fisher's factorial test, {lab} present, preterm vs full-term","unspecified",[[a,24-a],[b,45-b]],"NS","table 3, derived: n minus positive","rows: preterm / full-term; test per row not stated",reported_significant="false")
# ---- 677
paper(677,"neurosurgery (meta-analysis)","not_counts",0,0,"meta-analysis; chi-square only for heterogeneity")
# ---- 678
Q="For this, we used contingency tables and the chi-squared (χ2) test."
paper(678,"psychology (personality profiles, population sample)","counts","~19",13,"3 GOF tests (Table 4 full sample, Table 7), 3 gender tests (Table 4), temperament x network (Table 7, rows summed), 6 age / education tests (Tables 5-6); log-linear and gender-split follow-up tests not recorded (counts per gender and age not printed); Table 5 Creative-Reliable 50-59 = 88 vs Creative character 77",software="not stated",quote=Q,qloc="methods")
temp=[216,57,147,156,153,122,128,303,258,134,149,182,68,133,55,181]
char=[384,441,134,247,211,119,408,498]
add(678,"gof_multinomial","Chi-squared test, distribution of 16 temperament profiles vs chance (equal frequencies)","asymptotic",temp,"< 0.001","table 4 (full sample), exact","16 profiles in Table 4 order; null equal; df 15",null_probs=str([round(1/16,10)]*16).replace(" ",""),reported_statistic="X2(15)=442.7",
    method_quote="The distribution of temperament profiles within the sample was significantly different to what would be expected by chance, χ2 (15) = 442.7, p < 0.001.",method_quote_location="results text")
add(678,"gof_multinomial","Chi-squared test, distribution of 8 character profiles vs chance (equal frequencies)","asymptotic",char,"< 0.001","table 4 (full sample), exact","8 profiles; null equal; df 7",null_probs="[0.125,0.125,0.125,0.125,0.125,0.125,0.125,0.125]",reported_statistic="X2(7)=486.9",
    method_quote="The distribution of character profiles within the sample was also significantly different to what would be expected by chance, χ2 (7) = 486.9, p < 0.001.",method_quote_location="results text")
add(678,"gof_multinomial","Chi-squared test, integrated networks vs expected 50% / 37.5% / 12.5%","asymptotic",[1206,738,498],"< 0.001","table 4 (full sample), exact","Emotional-Unreliable, Organized-Reliable, Creative-Reliable",null_probs="[0.5,0.375,0.125]",reported_statistic="X2(2)=156.4",
    method_quote="For the integrated temperament-character networks, we performed a χ2 test with the expected frequencies set to reflect the proportion of character profiles included in the network (emotional-unreliable = 50%; organized-reliable = 37.5%; creative-reliable = 12.5%).",method_quote_location="results text")
add(678,"contingency_2xk","Chi-squared test, gender x temperament profile (16)","asymptotic",[[99,24,100,102,46,32,57,134,122,57,49,65,46,91,32,102],[117,33,47,54,107,89,71,169,136,77,100,117,22,42,23,79]],"< 0.001","table 4, exact","rows: men / women",reported_statistic="X2(15)=154.5")
add(678,"contingency_2xk","Chi-squared test, gender x character profile (8)","asymptotic",[[220,217,56,73,126,62,203,201],[164,223,78,174,85,57,205,297]],"< 0.001","table 4, exact","rows: men / women",reported_statistic="X2(7)=73.65")
add(678,"contingency_2xk","Chi-squared test, gender x integrated network (3)","asymptotic",[[566,391,201],[639,347,297]],"< 0.001","table 4, exact","rows: men / women",reported_statistic="X2(2)=19.20")
T7={"sct":[12,14,2,6,88,20,16,5,40,23,13,10,92,9,29,5],"scT":[7,16,2,9,54,38,25,35,36,37,13,37,64,19,28,21],"sCt":[1,3,3,6,26,5,13,13,5,6,11,5,11,2,17,7],"sCT":[3,7,0,9,20,15,22,44,2,2,11,22,13,10,29,38],
    "Sct":[10,24,1,6,21,5,6,2,31,27,15,27,19,6,7,4],"ScT":[1,11,2,11,11,12,9,5,4,16,6,15,2,3,3,8],"SCt":[22,31,31,46,20,15,24,33,17,23,29,61,13,5,24,14],"SCT":[12,27,14,88,18,24,34,45,12,22,30,126,2,3,16,25]}
EU=[sum(x) for x in zip(T7["sct"],T7["scT"],T7["sCt"],T7["sCT"])]; OR=[sum(x) for x in zip(T7["Sct"],T7["ScT"],T7["SCt"])]
add(678,"contingency_rxc","Chi-squared test, temperament profile (16) across integrated networks (3)","asymptotic",[EU,OR,T7["SCT"]],"< 0.001","table 7, derived: network rows summed over character profiles",
    "rows: Emotional-Unreliable, Organized-Reliable, Creative-Reliable; columns: 16 temperament profiles in Table 7 order",reported_statistic="X2(30)=537.6",
    method_quote="Confirming this, a chi-squared test indicated that the distribution of temperament profiles across the derived integrated temperament-character networks differed significantly to what would be expected by chance, χ2 (30) = 537.6, p < 0.001.",method_quote_location="results text")
def T(m): return [list(r) for r in zip(*m)]
age_t=[[15,32,37,35,39,25,33],[5,13,12,9,4,9,5],[20,25,21,28,18,21,14],[16,29,34,25,23,18,11],[21,40,26,25,17,12,12],[12,28,27,17,15,13,10],[18,24,24,22,16,16,8],[34,82,74,46,30,27,10],
       [19,21,26,32,50,51,59],[8,13,14,21,25,19,34],[5,14,19,16,23,31,41],[9,19,17,31,24,38,44],[4,10,8,18,13,12,3],[3,27,26,22,19,16,20],[1,5,5,13,10,16,5],[8,23,31,30,34,23,32]]
age_c=[[49,63,57,55,65,49,46],[43,70,66,48,71,72,71],[14,32,23,24,13,15,13],[25,42,31,30,32,35,52],[15,39,36,44,34,27,16],[8,18,13,18,19,15,28],[21,79,83,85,49,56,35],[23,62,92,86,77,78,80]]
age_n=[[131,207,177,157,181,171,182],[44,136,123,147,102,98,79],[23,62,92,86,88,78,80]]
edu_t=[[49,69,60,32],[8,15,23,11],[27,38,44,36],[22,33,59,41],[19,37,53,43],[15,29,42,35],[16,27,43,41],[27,60,107,108],[94,58,56,49],[53,25,28,26],[52,32,32,33],[59,53,33,36],[10,27,17,14],[30,34,37,29],[10,14,13,17],[37,45,46,51]]
edu_c=[[81,127,113,59],[129,108,122,75],[20,32,40,42],[57,61,66,57],[46,44,74,46],[37,31,25,25],[62,87,117,141],[96,106,136,157]]
edu_n=[[287,328,341,233],[145,162,216,212],[96,106,136,157]]
for nm,m,st,p in [("age cohort (7) x temperament profile (16)",age_t,"X2(90)=328.49","< 0.001"),("age cohort (7) x character profile (8)",age_c,"X2(42)=117.9","< 0.001"),("age cohort (7) x integrated network (3)",age_n,"X2(12)=58.77","< 0.001"),
                  ("education level (4) x temperament profile (16)",edu_t,"X2(75)=257.79","< 0.001"),("education level (4) x character profile (8)",edu_c,"X2(35)=128.04","< 0.001"),("education level (4) x integrated network (3)",edu_n,"X2(10)=48.55","< 0.001")]:
    add(678,"contingency_rxc",f"Chi-squared test, {nm}","asymptotic",T(m),p,"table 5, exact" if "age" in nm else "table 6, exact",
        "rows: "+("age cohorts 17-19 to 70+" if "age" in nm else "education levels primary to tertiary")+"; columns: profiles in table order"+("; 50-59 Creative-Reliable printed 88 (Creative character row: 77)" if nm.startswith("age cohort (7) x integrated") else ""),reported_statistic=st)
# ---- 679
paper(679,"oncology (breast cancer genomics)","no_counts",2,0,"chi-square tests of agreement between partitions (p = 1.1e-40, 4.4e-08); cross-tables not printed; sizes rows",
      quote="A very similar partition (chi-square, p = 1.1e-40) with a parallel overexpression pattern was identified on a microarray gene expression dataset also available from TCGA for a subset of the luminal-A samples used here (n = 265).",qloc="results text")
size(679,"contingency_2xk","chi-square, agreement of RNA-Seq partition (LumA-R1/R2) with microarray partition (n=265)","asymptotic",2,2,265,
     method_quote="A very similar partition (chi-square, p = 1.1e-40) with a parallel overexpression pattern was identified on a microarray gene expression dataset also available from TCGA for a subset of the luminal-A samples used here (n = 265).",method_quote_location="results text")
# ---- 680
Q="Binary variables were compared using Fisher’s exact test, and continuous variables were compared using the Mann–Whitney U or Kruskal–Wallis tests."
paper(680,"oncology (biliary tract cancer)","counts",12,12,"Table 5: ORR and DCR by 6 binary factors (n=44); Table 6 repeats the univariate p (one differs: 0.10 vs 0.096)",software="SPSS 29",quote=Q,qloc="methods")
for lab,g1,g2,ro,rd,po,pd in [("age (<65, >=65)",23,21,(6,4),(18,18),"0.58","0.53"),("sex (male, female)",21,23,(5,5),(16,20),"0.87","0.36"),("PS (0, 1)",35,9,(9,1),(29,7),"0.51","0.82"),
    ("chemotherapy line (primary, subsequent)",30,14,(9,1),(26,10),"0.096","0.23"),("biliary drainage (requiring, not requiring)",19,25,(4,6),(15,21),"0.82","0.67"),("disease state (metastasis, no metastasis)",19,25,(6,4),(13,23),"0.23","0.047")]:
    add(680,"contingency_2xk",f"Fisher's exact test, objective response by {lab}","exact",[[ro[0],g1-ro[0]],[ro[1],g2-ro[1]]],po,"table 5, derived: n minus responders",f"rows: the two levels (n={g1}, {g2}); columns: response, no response")
    add(680,"contingency_2xk",f"Fisher's exact test, disease control by {lab}","exact",[[rd[0],g1-rd[0]],[rd[1],g2-rd[1]]],pd,"table 5, derived: n minus disease control",f"rows: the two levels (n={g1}, {g2}); columns: disease control, no")
# ---- 681
Q="Comparisons were only made between dental practices using Chi-square tests."
paper(681,"dentistry (quality measures)","no_counts","~6",0,"chi-square tests between dental practices and SES groups; only % printed (Tables 2, 6, 8); sizes rows for the two re-restoration tests (n restorations printed); other tests: n not clear",software="SPSS Statistics 23 and SAS 9.4",quote=Q,qloc="methods")
size(681,"contingency_2xk","Chi-square test, re-restoration within 18 months (yes, no) across 4 dental practices, restorations in patients <18 years","asymptotic",4,2,1402,method_quote=Q,method_quote_location="methods")
size(681,"contingency_2xk","Chi-square test, re-restoration within 18 months (yes, no) across 4 dental practices, restorations in adults","asymptotic",4,2,17501,method_quote=Q,method_quote_location="methods")
# ---- 682
Q="The independent sample t-test, Mann–Whitney U-test, and Chi-squared test were conducted to determine the general characteristics and homogeneity of the pre-measured values in both groups."
paper(682,"physical therapy (low back pain RCT)","counts",2,2,"Table 1, experimental vs control (n=20 each)",software="SPSS 22.0",quote=Q+"|‡ Chi-squared test.",qloc="methods|table footnote")
add(682,"contingency_2xk","Chi-squared test, sex (male, female), experimental vs control","asymptotic",[[9,11],[10,10]],"0.752","table 1, exact","rows: experimental / control",reported_statistic="X2=0.100")
add(682,"contingency_2xk","Chi-squared test, age group (<50, 50-60, >60), experimental vs control","asymptotic",[[3,8,9],[2,9,9]],"0.879","table 1, exact","rows: experimental / control",reported_statistic="X2=0.259")
# ---- 683
paper(683,"haematology / vascular biology (mice)","not_counts",0,0,"ANOVA / Mann-Whitney on continuous measures")
# ---- 684
paper(684,"microbiology (methanogens)","not_counts",0,0,"ANOVA / Kruskal-Wallis on continuous measures; KS as normality test")
# ---- 685
paper(685,"public health (digital intervention RCT)","not_counts",0,0,"regression models; balance table with % only, no test on counts")
# ---- 687
Q="For sex, number of patients and teeth, and distribution of dental implants in the premolar and molar regions, the Chi-square test or Fischer’s exact test was performed, and odds ratio (OR) and 95% confidence interval (CI) were calculated."
paper(687,"otorhinolaryngology (maxillary sinus)","counts",10,9,"Table 1 (unadjusted), text (implants, unadjusted), Table 2 (age-adjusted subsets; tooth-level tests count teeth within patients); linear-by-linear test without counts not recorded",software="SPSS 23.0",quote=Q,qloc="methods")
add(687,"contingency_2xk","Chi-square test or Fisher's exact test, age group (<65, >=65), UBS vs MFB","unspecified",[[38,7],[29,27]],"0.001","table 1, exact","rows: UBS (45) / MFB (56)")
add(687,"contingency_2xk","Chi-square test or Fisher's exact test, sex (male, female), UBS vs MFB","unspecified",[[20,25],[19,37]],"0.309","table 1, exact","rows: UBS / MFB")
add(687,"contingency_2xk","Chi-square test or Fisher's exact test, dental implant placement, UBS vs MFB (all patients)","unspecified",[[1,44],[9,47]],"0.021","text, derived: n minus yes","rows: UBS (45) / MFB (56)")
for lab,a,na,b,nb,p in [("pathological maxillary teeth, patients",21,30,19,30,"0.583"),("dental implant, patients",1,30,5,30,"0.085"),("dental implant in odontogenic sinusitis, patients",1,21,5,19,"0.057"),
    ("pathological maxillary teeth, teeth",39,120,37,120,"0.781"),("dental implant, teeth",2,120,9,120,"0.031"),("dental implant in odontogenic sinusitis, teeth",2,84,9,76,"0.018")]:
    add(687,"contingency_2xk",f"Chi-square test or Fisher's exact test, {lab}, UBS vs MFB (age-adjusted subset)","unspecified",[[a,na-a],[b,nb-b]],p,"table 2, derived: total minus affected",
        f"rows: UBS / MFB (n/total {na}, {nb})"+("; teeth clustered within patients" if "teeth" in lab.split(", ")[-1] else ""))
# ---- 688
Q="The chi-square test according to Pearson was used for nonlinear test variables, with the level of significance being set at 5% (α = 0.05)."
paper(688,"orthopaedics (periprosthetic infection)","counts",11,11,"Tables 1-2 and reinfection rate, silver-coated (n=20) vs non-coated (n=14); reinfection p = 0.34 in the abstract and p = 0.97 in the results",software="Microsoft Excel",quote=Q,qloc="methods")
for lab,a,b,p,t in [("female sex",11,8,"0.91",1),("diabetes",9,6,"0.91",1),("drug immunosuppression",1,1,"0.80",1),("peripheral arterial disease",2,0,"0.21",1),("malignomas",0,2,"0.08",1),
    ("anticoagulation",6,4,"0.93",1),("rheumatism",1,1,"0.85",1),("multiple-stage replacement with cement spacer",16,10,"0.81",2),("multiple-stage replacement with temporary girdlestone",2,1,"0.71",2),("one-stage prosthesis replacement",4,3,"0.61",2)]:
    add(688,"contingency_2xk",f"Pearson chi-square test, {lab}, silver-coated vs non-coated","asymptotic",[[a,20-a],[b,14-b]],p,f"table {t}, derived: n minus yes","rows: SCG (20) / NSCG (14)")
add(688,"contingency_2xk","Pearson chi-square test, reinfection after healed reinfection, silver-coated vs non-coated","asymptotic",[[8,12],[8,6]],"0.34","abstract / text, derived: n minus reinfected","rows: SCG / NSCG; abstract p = 0.34, results text p = 0.97 for the same comparison")
# ---- 689
paper(689,"developmental neuroscience (autism genes)","no_counts",3,0,"chi-square on spindle defects (counts in figure); Fisher tests on gene sets with only OR and p; no sizes rows")
# ---- 690
paper(690,"environmental economics","not_counts",0,0,"regression; KS as normality test")
# ---- 691
paper(691,"ophthalmology (mouse model)","counts",1,1,"one Fisher test in the text; Table 1 (image, read) has incidences without tests",
      quote="Areas of continuous basal deposition underneath the RPE were evident in 11 of the 12 Nrf2−/− mice examined at advanced age (Fig. 2C and Table 1), but were rarely detected in age-matched wild-type controls (n = 1/10, P<0.001, Fisher's Exact Test).",qloc="results text")
add(691,"contingency_2xk","Fisher's Exact Test, sub-RPE basal deposition, Nrf2-/- vs wild-type aged mice","exact",[[11,1],[1,9]],"<0.001","text, derived: n minus yes","rows: Nrf2-/- (12) / wild-type (10)")
# ---- 692
paper(692,"oncology (ovarian cancer organoids)","not_counts",0,0,"Mann-Whitney on continuous lab measures")
# ---- 693
Q="We also compared the characteristics of patients transferred to other wards or other hospitals because of physical complications with those of all other patients by using a Mann–Whitney U-test for continuous variables and a ÷2 test for categorical data."
paper(693,"psychiatry (dementia ward)","counts",16,4,"Tables 3-4 (4 chi-square tests, 'NS'); 12 NPI subscale tests admission vs discharge shown only in Figure 1 (no counts; status counts, so no sizes rows); '÷2' in the XML is chi-square",software="SPSS 12.0J",quote=Q,qloc="methods")
add(693,"contingency_2xk","χ2 test, physical complications at admission (yes, no), discharged with vs without severe complications","asymptotic",[[46,13],[23,6]],"NS","table 3, exact","rows: without severe complications (59) / with (29)",reported_significant="false")
add(693,"contingency_2xk","χ2 test, antipsychotics at discharge (yes, no), discharged with vs without severe complications","asymptotic",[[34,25],[14,15]],"NS","table 3, exact","rows: without (59) / with (29)",reported_significant="false")
Q2="In addition, we compared the CDR and PSMS scores and the number of patients with BPSD both at admission and discharge between patients who were prescribed antipsychotics and those who were not prescribed antipsychotics by using a Mann–Whitney U-test for continuous variables and a ÷2 test for categorical data."
add(693,"contingency_2xk","χ2 test, BPSD at admission, antipsychotics vs no antipsychotics","asymptotic",[[44,3],[39,2]],"NS","table 4, derived: n minus BPSD","rows: antipsychotics (47) / none (41)",reported_significant="false",method_quote=Q2,method_quote_location="methods")
add(693,"contingency_2xk","χ2 test, BPSD at discharge, antipsychotics vs no antipsychotics","asymptotic",[[36,12],[27,13]],"NS","table 4, derived: n minus BPSD","rows: antipsychotics (48) / none (40)",reported_significant="false",method_quote=Q2,method_quote_location="methods")
# ---- 694
paper(694,"occupational health (questionnaire validation)","not_counts",0,0,"group comparisons of continuous scores; KS as normality test")
# ---- 695
paper(695,"psychology (adolescents)","not_counts",0,0,"MIMIC structural model; no test on counts")
# ---- 696
Q="T-tests were used to assess continuous variables and chi-square tests were used to assess categorical demographic differences."
paper(696,"urology / epidemiology (NHANES)","counts",17,17,"Tables 1-2 (stone formers; physical activity); NHANES: the text says weights were analyzed, the printed n and % are unweighted; the tests can be weighted",software="R 3.5.3 and SPSS 24.0",
      quote=Q+"|For categorical variables, P-values were analyzed by chi-square tests.",qloc="methods|table footnote")
t1=[("gender (male, female)",[1684,1672],[397,255],"<0.001"),("age (<60, >=60)",[1270,2086],[217,435],"0.027"),("race (5 groups)",[1072,924,607,361,392],[310,97,104,72,69],"<0.001"),
    ("education (3 levels)",[1179,746,1431],[214,144,294],"0.448"),("marital status (married, unmarried)",[1830,1526],[393,259],"0.007"),("BMI (<25, 25-29.9, >=30)",[464,983,1909],[72,171,409],"0.017"),
    ("hypertension (yes, no)",[2338,1018],[462,190],"0.544"),("smoking (never, former, current)",[1699,1132,525],[305,248,99],"0.099"),("physical activity (no, yes)",[2221,1135],[450,202],"0.160")]
for lab,a,b,p in t1:
    add(696,"contingency_2xk",f"Chi-square test, {lab}, non-stone formers vs stone formers","asymptotic",[a,b],p,"table 1, exact","rows: non-stone formers (3356) / stone formers (652); NHANES, weighting of the test not clear")
t2=[("gender (male, female)",[1311,1360],[770,567],"<0.001"),("age (<60, >=60)",[904,1767],[583,754],"<0.001"),("race (5 groups)",[951,651,495,309,265],[431,370,216,124,196],"<0.001"),
    ("education (3 levels)",[1099,616,956],[294,274,769],"<0.001"),("marital status (married, unmarried)",[1463,1208],[760,577],"0.214"),("BMI (<25, 25-29.9, >=30)",[347,735,1589],[189,419,729],"0.010"),
    ("hypertension (yes, no)",[1926,745],[874,463],"<0.001"),("smoking (never, former, current)",[1284,928,459],[720,452,165],"<0.001")]
for lab,a,b,p in t2:
    add(696,"contingency_2xk",f"Chi-square test, {lab}, no physical activity vs physical activity","asymptotic",[a,b],p,"table 2, exact","rows: no activity (2671) / activity (1337); NHANES, weighting of the test not clear")
# ---- 697
paper(697,"health economics (cost-effectiveness)","not_counts",0,0,"model-based analysis; no test on counts")
# ---- 698
Q="For behavior performance, two-sample Student’s t-test was used for continuous data, and chi-square test was used for categorical data."
paper(698,"neuroscience (insomnia fMRI)","counts",1,1,"Table 1: sex, patients (n=24) vs good sleepers (n=24)",software="IBM SPSS 21.0",quote=Q+"|**χ2 test was used.",qloc="methods|table footnote")
add(698,"contingency_2xk","χ2 test, sex (female, male), chronic primary insomnia vs good sleepers","asymptotic",[[17,7],[12,12]],"0.14","table 1, exact","rows: patients / good sleepers")
# ---- 699
paper(699,"epidemiology (metabolic syndrome)","no_counts","~20",0,"chi-square named for frequencies; Tables 2-3 compare age-adjusted prevalences (% with CI only); no sizes rows (subgroup n not printed)",software="Stata 15")
# ---- 700
paper(700,"ophthalmology (mouse model)","not_counts",0,0,"Mann-Whitney on continuous image measures")
# ---- 701
Q="Fisher exact or Pearson chi-square test were used to analyze the correlation between protein expression and clinicopathological indices."
paper(701,"oncology (triple-negative breast cancer)","counts",12,12,"Table 2: YAP1 and MST1/2 negative vs positive (n=112)",software="SPSS 22.0",quote=Q,qloc="methods")
t=[("age (<40, >=40)",[24,27],[19,42],".085",[30,45],[13,24],".683"),("size (<2, 2-5, >=5 cm)",[21,27,3],[23,31,7],".582",[25,45,5],[19,13,5],".375"),
   ("metastasis (absent, present)",[48,3],[47,14],".012",[60,15],[35,2],".043"),("histology grade (well, moderate, poor)",[29,21,1],[15,34,12],"<.001",[22,41,12],[22,14,1],".004"),
   ("LNM stage (0, 1-3, 4-9, >9)",[43,5,2,1],[22,28,8,3],"<.001",[36,29,7,3],[29,4,3,1],".014"),("TNM stage (I, II, III)",[29,19,3],[10,31,20],"<.001",[16,39,20],[23,11,3],"<.001")]
for lab,yn,yp,p1,mn,mp,p2 in t:
    add(701,"contingency_2xk",f"Fisher exact or Pearson chi-square test, {lab}, YAP1 negative vs positive","unspecified",[yn,yp],p1,"table 2, exact","rows: YAP1 negative / positive")
for lab,yn,yp,p1,mn,mp,p2 in t:
    add(701,"contingency_2xk",f"Fisher exact or Pearson chi-square test, {lab}, MST1/2 negative vs positive","unspecified",[mn,mp],p2,"table 2, exact","rows: MST1/2 negative / positive")
# ---- 702
Q="Comparison of continuous variables among groups was performed with the use of the independent samples Student’s t-test or Mann–Whitney U-test depending on the normality of the distribution, and categorical data were compared by X2 or Fisher’s exact test as appropriate."
paper(702,"critical care (tracheal injury)","counts","~37",34,"Table 1 (injury score >5: no n=84, yes n=65) and Table 2 (non-PPV n=106, PPV n=43); race and dyspnoea rows degenerate; Table 2 cardiovascular disease row (2 (6.5) / 8 (12.1)) not consistent with the group n, not recorded",quote=Q,qloc="methods")
for lab,a,b,p in [("male",60,38,"0.098"),("medication history",34,30,"0.487"),("beta-blocker",7,5,"0.887"),("CCB",20,13,"0.579"),("ACEI",2,6,"0.079"),("aspirin",6,2,"0.467"),
    ("glucose-lowering drugs",8,4,"0.453"),("alcohol involved",19,10,"0.269"),("smoking",12,8,"0.725"),("hypertension",33,21,"0.38"),("diabetes mellitus",13,5,"0.148"),
    ("immunosuppression",0,2,"0.189"),("cardiovascular disease",7,6,"0.847"),("heart failure",2,1,"1"),("chronic renal failure",1,3,"1")]:
    add(702,"contingency_2xk",f"X2 or Fisher's exact test, {lab}, tracheal injury score <=5 vs >5","unspecified",[[a,84-a],[b,65-b]],p,"table 1, derived: n minus yes","rows: score <=5 (84) / >5 (65)"+("; printed p = 1 looks not consistent with 1/84 vs 3/65" if lab=="chronic renal failure" else ""))
add(702,"contingency_2xk","X2 or Fisher's exact test, cause of ICU admission (7 categories), tracheal injury score <=5 vs >5","unspecified",[[5,10,3,10,43,6,7],[5,18,6,5,23,5,3]],"0.102","table 1, exact","rows: score <=5 / >5")
for lab,a,b,p in [("male",71,27,"0.625"),("medication history",41,23,"0.098"),("beta-blocker",7,5,"0.329"),("CCB",23,10,"0.836"),("ACEI",4,4,"0.229"),("aspirin",7,1,"0.439"),
    ("glucose-lowering drugs",10,2,"0.51"),("alcohol involved",23,6,"0.279"),("smoking",16,4,"0.347"),("hypertension",36,18,"0.363"),("diabetes mellitus",14,4,"0.507"),
    ("immunosuppression",1,1,"0.495"),("heart failure",7,6,"0.199"),("chronic renal failure",4,0,"0.325"),("septic shock",30,18,"0.109")]:
    add(702,"contingency_2xk",f"X2 or Fisher's exact test, {lab}, non-PPV vs PPV","unspecified",[[a,106-a],[b,43-b]],p,"table 2, derived: n minus yes","rows: non-PPV (106) / PPV (43)")
add(702,"contingency_2xk","X2 or Fisher's exact test, cause of ICU admission (7 categories), non-PPV vs PPV","unspecified",[[6,19,4,13,48,7,9],[4,9,5,2,18,4,1]],"0.274","table 2, exact","rows: non-PPV / PPV")
add(702,"contingency_2xk","X2 or Fisher's exact test, tracheal tube size (7.0, 7.5, 8.0), non-PPV vs PPV","unspecified",[[2,102,2],[0,43,0]],"1","table 2, exact","rows: non-PPV / PPV")
add(702,"contingency_2xk","X2 or Fisher's exact test, microbiological result (7 categories), non-PPV vs PPV","unspecified",[[41,19,10,17,3,0,16],[3,15,7,11,0,2,5]],"< 0.001","table 2, exact","rows: non-PPV / PPV")
add(702,"contingency_2xk","X2 or Fisher's exact test, specimen origin (undone, sputum, body fluid, blood), non-PPV vs PPV","unspecified",[[6,90,8,2],[0,40,3,0]],"0.432","table 2, exact","rows: non-PPV / PPV")
# ---- 703
Q="Age, sex, and comorbidity distribution between the stroke and comparison cohorts, expressed as number and percentage, was tested using the chi-square test and t-test."
paper(703,"neurology (post-stroke parkinsonism, claims data)","counts",17,17,"Table 1: total stroke vs comparison cohort (n=13,846 each)",software="SAS 9.4",quote=Q,qloc="methods")
add(703,"contingency_2xk","Chi-square test, age group (40-64, 65-74, >=75), total stroke vs comparison cohort","asymptotic",[[4586,4236,5024],[4887,4215,4744]],"0.001","table 1, exact","rows: stroke / comparison")
add(703,"contingency_2xk","Chi-square test, sex (female, male), total stroke vs comparison cohort","asymptotic",[[5988,7858],[6024,7822]],"0.66","table 1, exact","rows: stroke / comparison")
for lab,a,b,p in [("alcohol-related illness",805,846,"0.30"),("anxiety disorders",4349,4347,"0.98"),("mental disorders",7885,7787,"0.23"),("insomnia",9912,9931,"0.80"),("depression",1562,1589,"0.61"),
    ("head injury",950,1270,"0.001"),("COPD",4053,3907,"0.05"),("coronary artery disease",6578,6391,"0.02"),("diabetes",3722,3446,"0.08"),("hypertension",12115,12060,"0.32"),
    ("hyperlipidemia",6148,6076,"0.38"),("asthma",2000,1985,"0.28"),("cancer",638,698,"0.09"),("liver cirrhosis",454,431,"0.43"),("end stage renal disease",364,150,"0.001")]:
    add(703,"contingency_2xk",f"Chi-square test, {lab}, total stroke vs comparison cohort","asymptotic",[[a,13846-a],[b,13846-b]],p,"table 1, derived: n minus yes","rows: stroke (13,846) / comparison (13,846)")
# ---- 704
Q="The p‐value for categorical variables is from the chi‐squared test."
paper(704,"sports science / epigenetics (children)","counts",1,1,"Table 1: sex, control vs INT (n=20 each); the same sex row is repeated after 3 months (recorded once)",quote=Q,qloc="table footnote")
add(704,"contingency_2xk","chi-squared test, sex (m, f), control vs INT group","asymptotic",[[10,10],[7,13]],"> 0.05","table 1, exact","rows: control / INT")
# ---- 705
Q="†P-values are reported for t tests comparing means of continuous variables or χ2 tests comparing frequencies of categorical variables."
paper(705,"public health nutrition (cash transfer, Niger)","counts",11,11,"Table 1, cash (n=211) vs comparison (n=212) at three surveys; methods say Wald chi-squared tests; age-category p printed on one row (baseline 0.85, midline 0.41, endline 0.29), read as one test over all categories",software="Stata",
      quote="We used Student’s t test to compare means of continuous variables and Wald Chi-Squared tests to compare frequencies of categorical variables|"+Q,qloc="methods|table footnote")
add(705,"contingency_2xk","Wald chi-squared test, age category (6-8, 9-12, 13-24 months), cash vs comparison, baseline","asymptotic",[[48,42,122],[43,42,126]],"0.85","table 1, exact","rows: cash / comparison; cash row sums to 212")
add(705,"contingency_2xk","Wald chi-squared test, age category (6-8, 9-12, 13-24, 24+ months), cash vs comparison, midline","asymptotic",[[32,39,128,13],[29,34,141,7]],"0.41","table 1, exact","rows: cash / comparison; p printed on the 24+ row")
add(705,"contingency_2xk","Wald chi-squared test, age category (6-8, 9-12, 13-24, 24+ months), cash vs comparison, endline","asymptotic",[[15,44,135,19],[17,34,149,11]],"0.29","table 1, exact","rows: cash / comparison; cash row sums to 213")
add(705,"contingency_2xk","Wald chi-squared test, sex (female), cash vs comparison","asymptotic",[[109,102],[98,114]],"0.31","table 1, derived: n minus female","rows: cash (211) / comparison (212)")
for lab,a,b,p in [("breastfed, baseline",173,178,"0.59"),("breastfed, midline",166,172,"0.40"),("breastfed, endline",163,169,"0.54"),("CMAM enrolment, midline",7,5,"0.55"),("CMAM enrolment, endline",18,19,"0.88"),
    ("recently ill, baseline",99,91,"0.41"),("recently ill, midline",131,144,"0.21"),("recently ill, endline",127,139,"0.25")]:
    add(705,"contingency_2xk",f"Wald chi-squared test, {lab}, cash vs comparison","asymptotic",[[a,211-a],[b,212-b]],p,"table 1, derived: n minus yes","rows: cash (211) / comparison (212)")
# ---- 686
Q="Clinicopathological characteristics were compared between 2 phenotypes by the Chi-square test or Fisher exact test."
paper(686,"oncology (breast cancer)","counts",22,22,"Table 1 is an image (read): ER-/PgR+/HER2- (n=240) vs TNBC (n=348); recurrence rows among recurrent patients (denominators 48 and 80 from the %); taxane test from the text",software="SPSS 17.0",quote=Q,qloc="methods")
for lab,a,b,p in [("age (<=50, >50)",[135,105],[198,150],"0.933"),("menopausal status",[149,91],[207,141],"0.549"),("BMI (<25, >=25)",[121,119],[179,169],"0.867"),
    ("histology (IDC, other)",[214,26],[297,51],"0.214"),("grade (1-2, 3)",[150,90],[189,159],"0.051"),("lymphovascular invasion (no, yes)",[215,25],[308,40],"0.789"),
    ("tumor size (T1-T4)",[126,98,14,2],[145,174,20,9],"0.036"),("lymph nodes (N0-N3)",[133,59,31,17],[200,86,33,29],"0.587"),("adjuvant endocrine therapy (yes, no)",[183,57],[15,333],"<0.0001"),
    ("(neo)adjuvant chemotherapy (yes, no)",[213,27],[308,40],"1.000"),("anthracycline based chemotherapy (yes, no)",[208,32],[297,51],"1.0"),("surgical approach (BCS, MRM)",[33,207],[52,296],"0.722"),
    ("adjuvant radiation (yes, no)",[95,145],[134,214],"0.797")]:
    add(686,"contingency_2xk",f"Chi-square test or Fisher exact test, {lab}, ER-/PgR+/HER2- vs TNBC","unspecified",[a,b],p,"table 1 (image), exact" if "yes, no)" not in lab or "endocrine" in lab or "radiation" in lab or "invasion" in lab else "table 1 (image), derived: n minus yes","rows: ER-/PgR+/HER2- (240) / TNBC (348)")
add(686,"contingency_2xk","Chi-square test or Fisher exact test, taxane-based chemotherapy, ER-/PgR+/HER2- vs TNBC","unspecified",[[109,131],[188,160]],"0.031","table 1 (image) counts, p from results text; derived: n minus yes","rows: ER-/PgR+/HER2- (240) / TNBC (348)")
for lab,a,b,p in [("visceral/other recurrence",26,48,"0.581"),("lung recurrence",22,45,"0.277"),("liver recurrence",18,23,"0.332"),("brain recurrence",7,18,"0.359"),("bone recurrence",16,27,"1.0"),("local-regional relapse",20,27,"0.449")]:
    add(686,"contingency_2xk",f"Chi-square test or Fisher exact test, {lab} among recurrent patients, ER-/PgR+/HER2- vs TNBC","unspecified",[[a,48-a],[b,80-b]],p,"table 1 (image), derived: denominator from % (48, 80) minus yes","rows: recurrent ER-/PgR+/HER2- (48) / recurrent TNBC (80)")
add(686,"contingency_2xk","Chi-square test or Fisher exact test, number of metastases (1, 2, 3+), ER-/PgR+/HER2- vs TNBC","unspecified",[[17,18,13],[24,26,30]],"0.481","table 1 (image), exact","rows: ER-/PgR+/HER2- / TNBC (recurrent)")
# ---- 706
paper(706,"entomology (olfaction)","not_counts",0,0,"Kruskal-Wallis / Mann-Whitney on continuous responses")
# ---- 707
Q="Differences between patients with elevated and non-elevated PWV, as well as between patients with or without MACE, were compared using the unpaired Student’s t-test, or the Mann-Whitney U test for continuous variables, and the chi-square test or Fisher’s exact test for categorical variables, as appropriate."
paper(707,"cardiology (aortic stiffness, CMR)","counts",15,15,"Table 1 (English version), elevated (n=83) vs non-elevated PWV (n=180); Table 3 events tested by Cox HR, not recorded; quote from the Portuguese methods (the article is bilingual)",software="IBM SPSS Statistics 20.0",citation="Kaolawanich and Boonyasirinant 2022",
      quote="Diferenças entre pacientes com VOP elevada e não elevada, bem como entre pacientes com ou sem MACE, foram comparadas usando-se o teste t de Student não pareado, ou o teste U de Mann-Whitney para variáveis contínuas, e o teste qui-quadrado ou teste exato de Fisher para variáveis categóricas, conforme apropriado.",qloc="methods")
for lab,a,b,p in [("female",50,94,"0.23"),("hypertension",81,154,"0.01"),("diabetes mellitus",58,87,"0.001"),("hyperlipidemia",60,137,"0.51"),("coronary artery disease",20,35,"0.39"),
    ("prior revascularization",4,8,"0.89"),("ischemic stroke",3,10,"0.50"),("cigarette smoker",7,21,"0.43"),("ACEI or ARB",43,87,"0.60"),("aspirin",45,89,"0.47"),("beta blocker",38,86,"0.76"),
    ("calcium channel blocker",27,69,"0.36"),("statin",50,97,"0.34"),("myocardial ischemia",28,67,"0.58"),("late gadolinium enhancement",15,24,"0.32")]:
    add(707,"contingency_2xk",f"chi-square test or Fisher's exact test, {lab}, elevated vs non-elevated PWV","unspecified",[[a,83-a],[b,180-b]],p,"table 1, derived: n minus yes","rows: elevated PWV (83) / non-elevated (180)")
# ---- 708
paper(708,"chemistry (biophotovoltaics)","not_counts",0,0,"no statistical test on counts")
# ---- 709
Q="We employed one-way ANOVA and chi-square tests to evaluate differences in continuous and categorical variables among participants in distinct LE8 score groups, respectively."
paper(709,"cardiology / epidemiology (NHANES)","no_counts",11,0,"NHANES survey-weighted %, unweighted n; Table 1, three LE8 groups (n=22,298); sizes rows",software="R 4.1.2",quote=Q,qloc="methods")
size(709,"contingency_2xk","chi-square tests on weighted data, binary characteristics (gender, hypertension, diabetes, family history of CVD) across three LE8 groups","asymptotic",3,2,22298,ntests=4,method_quote=Q,method_quote_location="methods")
size(709,"contingency_rxc","chi-square tests on weighted data, 3-level characteristics (education, marital status, income, smoking, drinking, physical activity) across three LE8 groups","asymptotic",3,3,22298,ntests=6,method_quote=Q,method_quote_location="methods")
size(709,"contingency_rxc","chi-square test on weighted data, race/ethnicity (5 groups) across three LE8 groups","asymptotic",3,5,22298,method_quote=Q,method_quote_location="methods")
# ---- 710
Q="Possible group differences in characteristics and frequencies of complications and outcomes were tested using the Pearson's chi‐squared test and an independent two‐sample t‐test for categorical and continuous data, respectively."
paper(710,"obstetrics / neurology (epilepsy)","no_counts",30,0,"only percentages; 15 binary characteristics and outcomes, epilepsy (n=110) vs healthy (n=16,783) and vs chronic disease (n=1,345); counts not rebuilt (one-decimal % of the large groups are not unique); sizes rows",software="SPSS 23",quote=Q,qloc="methods")
size(710,"contingency_2xk","Pearson's chi-squared test, binary characteristics and obstetric outcomes, epilepsy vs healthy (Tables 1-2)","asymptotic",2,2,16893,ntests=15,method_quote=Q,method_quote_location="methods")
size(710,"contingency_2xk","Pearson's chi-squared test, binary characteristics and obstetric outcomes, epilepsy vs chronic disease (Tables 1-2)","asymptotic",2,2,1455,ntests=15,method_quote=Q,method_quote_location="methods")
# ---- 711
paper(711,"infectious diseases (case report abstract)","not_research",0,0,"conference abstract / case report")
# ---- 712
Q="Continuous variables were compared by 1-way ANOVA; the Student–Newman–Keuls test was used for analyzing intergroup differences and the Chi-square test for categorical variables."
paper(712,"cardiology (atrial fibrillation)","counts",6,6,"Table 1 is an image (read): sinus rhythm (116), paroxysmal AF (80), persistent AF (115); chi-square values of log-rank tests not in scope",software="SPSS 20.0",quote=Q,qloc="methods")
for lab,ys,p in [("sex male",[75,46,73],"0.569"),("diabetes mellitus",[23,18,28],"0.708"),("hypertension",[65,46,69],"0.827"),("myocardial infarction",[6,4,1],"0.149"),("smoking",[34,17,24],"0.255"),("alcoholism",[26,12,21],"0.416")]:
    add(712,"contingency_2xk",f"Chi-square test, {lab}, sinus rhythm vs paroxysmal AF vs persistent AF","asymptotic",[ys,[n-y for y,n in zip(ys,[116,80,115])]],p,"table 1 (image), derived: n minus yes","rows: yes / no; columns: SR (116), paroxysmal (80), persistent (115)")
# ---- 713
paper(713,"obesity / psychology","not_counts",0,0,"Mann-Whitney on questionnaire score changes; proportions without tests")
# ---- 714
paper(714,"nephrology / bone","not_counts",0,0,"t / Mann-Whitney / Spearman on continuous measures")
# ---- 715
Q="The Mann-Whitney U-test as well as one way analysis of variance (ANOVA) was used to compare differences between the study groups."
paper(715,"genetics (male infertility)","counts",3,2,"Table 1: microdeletion yes/no compared as 0/1 values (mean ± SD), test per comparison not stated (Mann-Whitney or ANOVA); recorded as rank tests with 2 levels; 'total TTY2' row (1 vs 10 deletions) counts deletions, not recorded",software="SPSS 19.0",quote=Q,qloc="methods")
add(715,"rank_ties","Mann-Whitney U-test or one-way ANOVA (not stated), TTY2L2A microdeletion (0/1), normal vs NOA","unspecified",[[29,1],[26,4]],"<0.05","table 1, derived: 30 minus deletions","per-level counts [no deletion, deletion]; rows: normal (30) / NOA (30)",exact_stat="mwu")
add(715,"rank_ties","Mann-Whitney U-test or one-way ANOVA (not stated), TTY2L12A microdeletion (0/1), normal vs NOA","unspecified",[[30,0],[24,6]],"<0.01","table 1, derived: 30 minus deletions","per-level counts [no deletion, deletion]; rows: normal / NOA",exact_stat="mwu")
