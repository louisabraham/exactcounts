# ---- 401
P(401,"medicine (hematology, critical care)","counts",9,9,"research letter; Table 1 MET call no vs yes; categorical rows Pearson chi2 or Fisher (gtsummary-style footnote, test per row not stated)")
q="b Wilcoxon rank-sum test; Pearson χ2; Fisher exact test."; ql="table footnote"
t="Pearson chi-square or Fisher exact test (not stated per row), "
R(401,"contingency_2xk",t+"sex male, MET call no vs yes (2x2)",[[19,18],[9,6]],"0.6","unspecified","table 1, derived: female = 37 - 19",notes="rows: no MET / MET; columns: male / female; 19 (51%) fits a denominator of 37, not 38; overall 28 (54%) fits 52",quote=q,qloc=ql,sw="R 4.1.0")
R(401,"contingency_2xk",t+"toxicity (none, CRS, ICANS, both), MET call no vs yes (2x4)",[[11,20,1,4],[0,4,1,8]],"< 0.001","unspecified","table 1, exact",notes="rows: no MET / MET; columns sum to 36 and 13 (missing data)",quote=q,qloc=ql,sw="R 4.1.0")
R(401,"contingency_2xk",t+"grade of CRS 1-4, MET call no vs yes (2x4)",[[17,7,1,0],[10,1,2,1]],"0.15","unspecified","table 1, exact",notes="rows: no MET / MET; columns: grade 1-4",quote=q,qloc=ql,sw="R 4.1.0")
R(401,"contingency_2xk",t+"grade of ICANS 1-4, MET call no vs yes (2x4)",[[4,1,0,0],[1,2,5,3]],"0.038","unspecified","table 1, exact",notes="rows: no MET / MET; columns: grade 1-4",quote=q,qloc=ql,sw="R 4.1.0")
for nm,a,b,p in [("tocilizumab",16,13,"0.003"),("siltuximab",1,6,"0.001"),("steroids",5,4,"0.3"),("ICU admission",1,12,"< 0.001"),("90-d mortality",1,8,"< 0.001")]:
    R(401,"contingency_2xk",t+nm+", MET call no vs yes (2x2)",[[a,38-a],[b,15-b]],p,"unspecified","table 1, derived: no = group n minus yes",notes="rows: no MET (n=38) / MET (n=15); columns: yes / no",quote=q,qloc=ql,sw="R 4.1.0")
# ---- 402
P(402,"medicine (urogynecology)","no_counts",2,0,"Pearson chi-square named for categorical variables; hormonal status (P = 0.412) and POP-Q (P = 0.738) compared over 3 groups in the text, per-group counts not printed (Table 1 gives only the total); sizes row for hormonal status; POP-Q test and levels not clear, no sizes row")
SZ(402,"contingency_2xk","Pearson's chi-squared test, hormonal status (menopause yes / no) among continent, SUI and DO groups",3,2,91,"asymptotic",quote="Pearson's chi-squared test ( χ 2 ) was used to compare categorical variables.",qloc="methods",sw="GraphPad Prism 5.0",notes="text: hormonal status ( P = 0.412); groups of 31, 30, 30")
# ---- 403
P(403,"medicine (pediatric surgery)","counts",1,1,"Table 1 chi-square age group x gender; Table 2 has counts but no test")
R(403,"contingency_2xk","Chi-square test, age groups (0-2 ... 15-17) by gender (2x6)",[[1,6,7,16,13,7],[0,2,10,8,4,2]],"0.706","asymptotic","table 1, exact",stat="X2=3.601",notes="rows: M / F; columns: age groups 0-2, 3-5, 6-8, 9-11, 12-14, 15-17",quote="Student’s t -test, ANOVA, Chi-square, and Fisher’s test were used for comparisons, and p values of ≤0.05 were considered statically significant.|Χ 2 Test",qloc="methods|table header",sw="SPSS")
# ---- 404
P(404,"veterinary medicine (epidemiology)","counts",12,12,"Table 3, Fisher exact tests of PVE (dogs) and FPL (cats) by 6 factors")
q="Fisher’s exact test was carried out to assess associations between the categorized response variable of PVE/FPL and the selected independent variables (breed, gender, age, BCS, and vaccination).|Association between parvoviral enteritis/feline panleukopenia and the selected factors through Fisher’s exact test."
for sp,dat in [("parvoviral enteritis (dogs)",[("source pet / rescued",[[29,51],[1,7]],"0.256"),("breed local / exotic",[[7,29],[23,29]],"0.022"),("gender male / female",[[23,42],[7,16]],"0.800"),("age <5m / >5m",[[21,27],[9,31]],"0.044"),("BCS 1-2 / 3-4",[[20,14],[10,44]],"<0.001"),("vaccination yes / no",[[7,19],[23,39]],"0.462")]),
               ("feline panleukopenia (cats)",[("source pet / rescued",[[26,101],[0,2]],"1"),("breed local / exotic",[[22,69],[4,34]],"0.09"),("gender male / female",[[10,48],[16,55]],"0.51"),("age <5m / >5m",[[17,55],[9,48]],"0.37"),("BCS 1-2 / 3-4",[[25,65],[1,38]],"0.001"),("vaccination yes / no",[[2,37],[24,66]],"0.004")])]:
    for nm,c,p in dat:
        R(404,"contingency_2xk",f"Fisher's exact test, {sp} by {nm} (2x2)",c,p,"exact","table 3, exact",notes=f"rows: {nm}; columns: yes / no",quote=q,qloc="methods|table header",sw="STATA 14")
# ---- 405-409
P(405,"biomedical research (oncology, mouse models)","no_counts",1,0,"chi-square test for tumor take in mice named in methods; tumor take counts and result not in the main text (likely in SI Appendix); no sizes row (n not known)")
P(406,"education (geography)","not_counts",0,0,"Mann-Whitney U on enrollment rates of 4 urban vs 4 rural schools (continuous rates, not counts)")
P(407,"nutrition (survey epidemiology)","no_counts",20,0,"KNHANES survey; chi-square on weighted % (SAS survey procedures); all tables are images; survey-weighted tests, no sizes rows (as ranks 131, 156, 171); n_tests_on_counts is an estimate")
P(408,"veterinary medicine (critical care)","not_counts",0,0,"Table 2 gives counts by 3 groups but no test on them; only ANOVA and normality tests")
P(409,"psychology","not_counts",0,0,"chi-square only as CFA / SEM model fit")
# ---- 410
P(410,"medicine (head and neck oncology)","counts",4,4,"post-stratification chi-square; Tables 1, 3 and text (T-stage tables rebuilt from the text)")
q="A stratified analysis of the effect modifiers, that is, tumor thickness, T-stage and grading was also performed, as well as a post-stratification chi-square test."
R(410,"contingency_2xk","post-stratification chi-square test, neck nodal metastasis by tumor thickness <= 5 mm / > 5 mm (2x2)",[[0,49],[20,9]],"< 0.0001","asymptotic","table 1, exact",notes="rows: thickness <= 5 mm / > 5 mm; columns: metastasis yes / no",quote=q,qloc="methods",sw="SPSS 20")
R(410,"contingency_2xk","post-stratification chi-square test, tumor thickness <= 5 mm / > 5 mm by T-stage T1 / T2 (2x2)",[[23,2],[26,27]],"< 0.0001","asymptotic","text (results), exact",notes="rows: T1 / T2; columns: thickness <= 5 mm / > 5 mm",quote=q,qloc="methods",sw="SPSS 20")
R(410,"contingency_2xk","post-stratification chi-square test, neck nodal metastasis by T-stage T1 / T2 (2x2)",[[0,25],[20,33]],"< 0.0001","asymptotic","text (results), derived: T1 no = 25 - 0",notes="rows: T1 / T2; columns: metastasis yes / no; text says T1 (n = 25) showed no metastasis",quote=q,qloc="methods",sw="SPSS 20")
R(410,"contingency_2xk","post-stratification chi-square test, neck nodal metastasis by tumor grade (well, moderate, poor) (2x3)",[[1,10,9],[22,29,7]],"0.001","asymptotic","table 3, exact",notes="rows: metastasis yes / no; columns: well, moderately, poorly differentiated",quote=q,qloc="methods",sw="SPSS 20")
# ---- 411
P(411,"medicine (head and neck oncology)","not_counts",0,0,"Table 2 univariate analysis of response (ICR/CR) by factors gives odds ratios and P; the test is not named and the P values fit a Wald test of logistic regression (EGFR: OR 0.08, P = 0.0267; Fisher gives 0.045); Mann-Whitney only on measurements")
# ---- 412
P(412,"medicine (intensive care, COVID-19)","counts",19,18,"Tables 1-2 Pearson chi-square by mortality and by IMV; Table 3 mortality over 3 groups (p 0,000) with an unclear footnote letter (b = Tamhane), not recorded")
q="The qualitative variables were expressed in percentages and compared using either the chi-square test or Fisher's exact test.|b Pearson Chi-Square"; ql="methods|table footnote"
for nm,a,b,p in [("comorbidities",25,30,"0.240"),("hypertension",16,21,"0.241"),("DM",11,12,"0.567"),("CAD",7,11,"0.249"),("cancer",2,6,"0.149"),("asthma",5,10,"0.149"),("CRF",3,2,"0.472"),("IMV treatment",12,35,"0.000")]:
    pass
R(412,"contingency_2xk","Pearson chi-square, gender by ICU mortality (2x2)",[[15,19],[7,29]],"0.024","asymptotic","table 1, exact",notes="rows: survivors (n=34) / died (n=36); columns: female / male",quote=q,qloc=ql,sw="SPSS 21")
for nm,a,b,p in [("comorbidities",25,30,"0.240"),("hypertension",16,21,"0.241"),("DM",11,12,"0.567"),("CAD",7,11,"0.249"),("cancer",2,6,"0.149"),("asthma",5,10,"0.149"),("CRF",3,2,"0.472"),("IMV treatment",12,35,"0.000")]:
    R(412,"contingency_2xk",f"Pearson chi-square, {nm} by ICU mortality (2x2)",[[a,34-a],[b,36-b]],p,"asymptotic","table 1, derived: no = group n minus yes",notes="rows: survivors (n=34) / died (n=36); columns: yes / no",quote=q,qloc=ql,sw="SPSS 21")
R(412,"contingency_2xk","Pearson chi-square, gender by IMV need (2x2)",[[9,14],[13,34]],"0,241","asymptotic","table 2, exact",notes="rows: no IMV (n=23) / IMV (n=47); columns: female / male",quote=q,qloc=ql,sw="SPSS 21")
for nm,a,b,p in [("comorbidities",16,39,"0,165"),("hypertension",10,27,"0,199"),("DM",9,14,"0,302"),("CAD",5,13,"0,411"),("cancer",2,6,"0,474"),("asthma",3,12,"0,190"),("CRF",2,3,"0,534"),("mortality",1,35,"0,000")]:
    R(412,"contingency_2xk",f"Pearson chi-square, {nm} by IMV need (2x2)",[[a,23-a],[b,47-b]],p,"asymptotic","table 2, derived: no = group n minus yes",notes="rows: no IMV (n=23) / IMV (n=47); columns: yes / no",quote=q,qloc=ql,sw="SPSS 21")
# ---- 413
P(413,"medicine (neurology, COVID-19)","counts",9,9,"Table 1 counts over 4 ventilation subgroups (IOT, NIV, VMK, AA); chi-square named for categorical variables; 2 tests with p in the text, 7 'no differences' without p (recorded with empty p, as rank 274)")
q="Patient characteristics were compared using Student’s t -test or chi-square for continuous and categorical variables, respectively."
N=[19,55,31,39]
R(413,"contingency_2xk","chi-square, shortness of breath among IOT, NIV, VMK, AA subgroups (2x4)",[[9,20,6,7],[19-9,55-20,31-6,39-7]],"0.0412","asymptotic","table 1, derived: no = group n minus yes",notes="rows: yes / no; columns: IOT (19), NIV (55), VMK (31), AA (39); text gives AA 17.4%, table 7 (17.9%)",quote=q,qloc="methods",sw="Prism 9")
R(413,"contingency_2xk","chi-square, anosmia and ageusia among IOT, NIV, VMK, AA subgroups (2x4)",[[1,2,6,8],[18,53,25,31]],"0.0315","asymptotic","table 1, derived: no = group n minus yes",notes="rows: yes / no; columns: IOT, NIV, VMK, AA; text gives IOT 1.1%, table 1 (5.3%)",quote=q,qloc="methods",sw="Prism 9")
for nm,c in [("any comorbidity",[12,37,16,18]),("fever",[14,38,22,27]),("cough",[7,23,10,15]),("myalgia or arthralgia",[5,9,11,10]),("diarrhea",[9,6,6,3]),("sputum production",[0,2,0,1]),("neurological symptoms",[2,7,4,2])]:
    R(413,"contingency_2xk",f"chi-square, {nm} among IOT, NIV, VMK, AA subgroups (2x4)",[c,[n-x for n,x in zip(N,c)]],"","asymptotic","table 1, derived: no = group n minus yes",sig="false",notes="rows: yes / no; columns: IOT, NIV, VMK, AA; no p printed, text: no differences among the four subgroups",quote=q,qloc="methods",sw="Prism 9")
# ---- 414
P(414,"biomedical research (hepatology, microRNA)","counts",5,5,"Table 2 miR-21 high/low by 5 factors; the paper names Mann-Whitney and Kruskal-Wallis, but the 4 printed 2x2 p-values equal the two-sided Fisher exact p (1.000, 0.669, 0.358, 0.024); recorded as tables with method unspecified (coordinator: check)")
q="To better understand the potential roles of serum exosomal miR-21 in HCC development and progression, the Mann-Whitney test and Kruskal-Wallis test were performed to determine the potential association of serum exosomal miR-21 levels with various clinicopathological features of HCC."
for nm,c,p in [("age <60 / >=60",[[7,4],[11,8]],"1.000"),("gender male / female",[[13,10],[5,2]],"0.669"),("HBsAg positive / negative",[[13,11],[5,1]],"0.358"),("liver cirrhosis presence / absence",[[11,12],[7,0]],"0.024")]:
    R(414,"contingency_2xk",f"Mann-Whitney test as named (printed p equals Fisher exact), miR-21 low / high by {nm} (2x2)",c,p,"unspecified","table 2, exact",es="prob",notes=f"rows: {nm}; columns: low / high miR-21; test named Mann-Whitney, p matches two-sided Fisher exact",quote=q,qloc="results text",sw="STATA 10.0")
R(414,"contingency_2xk","Kruskal-Wallis test as named, miR-21 low / high by tumor stage I, II, III-IV (2x3)",[[9,5,4],[1,2,9]],"0.001","unspecified","table 2, exact",es="prob",notes="rows: low / high miR-21; columns: stage I, II, III-IV; test named Kruskal-Wallis; the other p-values of the table equal Fisher exact",quote=q,qloc="results text",sw="STATA 10.0")
P(415,"education (psychology)","not_counts",0,0,"chi-square only as SEM model fit and chi-square difference of nested models")
# ---- 416
P(416,"medicine (cardiology)","counts",50,50,"Tables 1-4: chi-square tests of categorical variables by BMI group (3), diabetes status (3) and obesity x diabetes (4); levels as printed (some do not sum to N); Table 3 footnote: no shows / unable to determine excluded, layout of these tests not clear")
q="Continuous variables were presented as mean ± standard deviation (SD) and compared using Wilcoxon rank-sum tests, while categorical variables were expressed as percentages and compared using chi-square tests."
def fam(c): return "contingency_2xk" if len(c)==2 else "contingency_rxc"
def T416(tab,grp,N,items):
    for nm,c,p in items:
        if len(c)==1:
            c=[c[0],[n-x for n,x in zip(N,c[0])]]; src=f"table {tab}, derived: no = group n minus yes"; o="rows: yes / no"
        else:
            src=f"table {tab}, exact"; o="rows: levels as printed"
        R(416,fam(c),f"chi-square test, {nm} by {grp} ({len(c)}x{len(c[0])})",c,p,"asymptotic",src,notes=f"{o}; columns: {grp}",quote=q,qloc="methods")
g1="BMI group (normal, overweight, obese)"; N1=[116,96,178]
T416(1,g1,N1,[("male sex",[[71,59,97]],"0.396"),("insurance plan (Medicare, Medicaid, others)",[[51,37,61],[44,40,83],[21,19,34]],"0.542"),
 ("race and ethnicity (Black, White and Hispanic, others)",[[79,75,134],[29,9,22],[8,12,22]],"0.009*"),("living condition (permanent, homeless/extended care, unable to determine)",[[97,75,161],[14,17,8],[5,4,9]],"0.012*"),
 ("income (employer, social security, others)",[[5,5,34],[47,40,60],[64,51,84]],"<0.001*"),("smoking yes",[[47,29,48]],"0.045*"),("CKD",[[69,64,94]],"0.103"),("hypertension",[[104,86,164]],"0.692"),
 ("type 1 diabetes",[[1,0,1]],"0.667"),("type 2 diabetes",[[57,65,98]],"0.055*"),("dyslipidemia",[[48,47,86]],"0.428"),("coronary artery disease",[[34,39,47]],"0.052"),("atrial fibrillation",[[23,25,39]],"0.553"),
 ("atrial flutter",[[4,8,6]],"0.203"),("OSA/sleep apnea",[[3,5,52]],"<0.001*"),("COPD/asthma",[[34,32,69]],"0.237"),("CVA/TIA",[[22,29,29]],"0.023*"),("anemia",[[75,56,89]],"0.041*"),("depression",[[12,9,25]],"0.440"),("heart failure prior to index hospitalization",[[77,70,118]],"0.479")])
L=["follow-up appointment within 7 days (yes, longer, not scheduled)","attended follow-up appointment (yes, unable to determine, 1st appointment scheduled)","any appointments attended (yes / no)","number of appointments attended (<5 / >5)","readmitted within 30 days (yes / no)","readmission related to CHF (yes / no)","number of all-time hospitalizations (<5, >5, none)","HF admissions in past 6 months (0 / >1)","readmissions after index hospitalization (<5, >5, none)","CHF-related readmissions (<5, >5, none)"]
T416(2,g1,N1,list(zip(L,[[[24,22,44],[58,43,73],[34,31,61]],[[31,26,61],[36,29,61],[5,4,7]],[[45,43,91],[68,50,85]],[[34,35,73],[11,8,18]],[[26,15,19],[87,78,157]],[[16,14,15],[10,1,4]],[[57,50,86],[13,17,24],[44,29,66]],[[74,64,133],[42,32,43]],[[64,49,84],[9,9,11],[43,38,83]],[[51,31,68],[2,5,2],[63,60,108]]],
 ["0.681","0.478","0.140","0.766","0.022*","0.052","0.503","0.211","0.776","0.126"])))
T416(3,"diabetes status (normal, pre-diabetes, diabetes)",[85,84,153],list(zip(L,[[[16,20,41],[35,43,64],[34,21,48]],[[25,34,42],[33,23,47],[3,3,8]],[[41,48,66],[40,35,84]],[[36,34,53],[5,14,13]],[[15,12,27],[66,71,123]],[[10,10,20],[5,2,7]],[[37,45,79],[10,7,31],[37,31,42]],[[58,61,103],[27,23,51]],[[42,44,75],[6,5,16],[37,35,62]],[[36,36,58],[2,2,4],[47,46,91]]],
 ["0.016*","0.034*","0.041*","0.047*","0.437","0.326","<0.001*","0.358","0.179","0.389"])))
T416(4,"group (CHF alone, CHF and obesity, CHF and diabetes, CHF diabetes and obesity)",[72,91,64,87],list(zip(L,[[[18,21,17,23],[35,38,29,35],[19,32,18,29]],[[21,32,13,29],[22,33,18,28],[0,3,4,4]],[[32,47,22,44],[39,42,39,43]],[[23,39,19,34],[9,8,3,10]],[[14,4,12,15],[57,85,49,72]],[[9,1,6,14],[5,3,6,1]],[[36,40,32,46],[8,3,9,21],[28,46,22,20]],[[47,74,43,59],[25,17,21,30]],[[37,40,31,44],[6,1,6,10],[29,50,27,33]],[[30,31,21,37],[3,1,3,1],[39,59,40,49]]],
 ["0.886","0.061","0.192","0.523","0.006","0.014","<0.001","0.007","0.058","0.336"])))
P(417,"microbiology","not_counts",0,0,"Wilcoxon on Hill numbers (continuous); PERMANOVA")
P(418,"nutrition (systematic review)","not_research",0,0,"systematic review / meta-analysis; chi-square only as heterogeneity test")
# ---- 419
P(419,"pediatrics (psychology, survey)","counts","~90",7,"Table 2 counts (north vs south); Tables 3-5 (about 80 tests by sex, region, age group) give only percentages of large groups, not recorded and no sizes rows (as rank 250)")
q="The chi–square test or Fisher's exact test, when the frequency was ≤5, was performed to compare the frequency of answers for each question between groups.|The same tests were used to compare the difference in the frequency of a single response between groups."
t="chi-square test or Fisher's exact test (frequency <= 5), "
R(419,"contingency_2xk",t+"sex (females / males), northern vs southern Italy (2x2)",[[800,490],[497,277]],"0.317","unspecified","table 2, exact",notes="rows: north / south; columns: females / males; all cells > 5, the stated rule gives chi-square",quote=q,qloc="methods")
R(419,"contingency_2xk",t+"age group 11-13 / 14-19, northern vs southern Italy (2x2)",[[287,1003],[87,687]],"<0.0001","unspecified","table 2, exact",notes="rows: north / south; columns: 11-13 / 14-19 years",quote=q,qloc="methods")
R(419,"contingency_2xk",t+"school type (professional, technical, high school, middle school), northern vs southern Italy (2x4)",[[158,144,660,328],[222,124,325,103]],"<0.0001","unspecified","table 2, exact",notes="rows: north / south; columns: school types",quote=q,qloc="methods")
for nm,a,b,p in [("professional institute",158,222,"<0.0001"),("technical institute",144,124,"0.01"),("high school-liceo",660,325,"<0.0001"),("middle school",328,103,"<0.0001")]:
    R(419,"contingency_2xk",t+f"{nm} vs other schools, northern vs southern Italy (2x2)",[[a,1290-a],[b,774-b]],p,"unspecified","table 2, derived: other = group N minus level",notes="rows: north (1,290) / south (774); columns: this school type / other; single-response test as described in methods",quote=q,qloc="methods")
# ---- 420
P(420,"sports medicine (pediatrics)","no_counts",2,0,"weight status (4 classes) by sex, by BMI (p = 0.375) and by fat mass (p < 0.001); only in Figure 1 as percentages; 2 sizes rows")
q="The Chi-square test with Yate’s continuity correction was used for comparisons of categorical variables, and the Mann–Whitney’s U-test was used for comparisons of non-normally distributed continuous variables."
SZ(420,"contingency_2xk","Chi-square test with Yates' continuity correction, weight status by BMI (IOTF: under, normal, overweight, obese) by sex",4,2,1046,"asymptotic",quote=q,qloc="methods",sw="IBM SPSS 23.0",notes="p = 0.375; 620 males, 426 females; counts only as percentages in Figure 1")
SZ(420,"contingency_2xk","Chi-square test with Yates' continuity correction, weight status by fat mass (under fat, normal, overfat, obese) by sex",4,2,1046,"asymptotic",quote=q,qloc="methods",sw="IBM SPSS 23.0",notes="p < 0.001; counts only as percentages in Figure 1")
# ---- 421
P(421,"medicine (nephrology, sepsis)","counts",1,1,"Table 2 gender, non-AKI vs AKI (p compares these two groups, footnote)")
R(421,"contingency_2xk","Pearson chi-square test, male gender, non-AKI vs AKI group (2x2)",[[26,8],[17,11]],"0.180","asymptotic","table 2, derived: female = group n minus male",notes="rows: non-AKI (n=34) / AKI (n=28); columns: male / female; control group not in the test (footnote)",quote="Categorical data were presented as frequencies and proportions ( n , %), with group comparisons performed using the Pearson chi‐square ( χ ²) test.",qloc="methods",sw="SPSS 25.0; GraphPad Prism 7.0.1")
# ---- 422
P(422,"medicine (obstetrics, smoking cessation RCT)","counts",3,1,"Table 1 footnote Fisher test (alcohol); chi-square on NRT / behavioural support use (no counts per group, 'similar') and on adverse events (217 (55%) vs 219 (56%), no p, denominators not stated): counted, not recorded; primary outcomes by logistic regression")
R(422,"contingency_2xk","Fisher's exact test, >3 alcoholic drinks on a drinking day, physical activity vs control group (2x2)",[[14,74],[3,76]],"0.011","exact","table 1, rebuilt: denominators 88 and 79 from 14 (16%), 3 (4%) and 784 - 617 = 167 drinkers",rec="footnote: excludes 617 women not consuming alcohol (167 left); 14/88 = 15.9%, 3/79 = 3.8%",notes="rows: physical activity / control; columns: yes / no",quote="***Significant difference between groups (P=0.011), using Fisher’s exact test.",qloc="table footnote",sw="not stated")
# ---- 423
P(423,"genetics (splicing)","counts",2,1,"Fisher tests: SRE changes by splicing effect (text, recorded) and T vs non-T mutations by splicing effect (p = 0.0002, counts only in supplementary Table S1: sizes row); Mann-Whitney on scores (continuous)")
q="The comparison of mutation frequency to T and other nucleotides, and of prediction of SRE changes in the AG-dependent and AG-independent 3′ss were both accomplished using Fisher’s exact test."
R(423,"contingency_2xk","Fisher's exact test, predicted SRE changes (whole sequence as exonic), splicing-affecting (N=13) vs non-affecting (N=12) mutations (2x2)",[[11,2],[2,10]],"<0.01","exact","text (results), derived: no = group N minus yes",notes="rows: affecting / non-affecting; columns: SRE change predicted yes / no; group N from Table 1 header",quote=q+"|reaching statistical significance at p<0.01 (Fisher’s exact test; Table S5 in File S1 and Table S6 )",qloc="methods|results text",sw="STATISTICA 10")
SZ(423,"contingency_2xk","Fisher's exact test, T vs non-T mutant nucleotide, splicing-affecting vs non-affecting mutations",2,2,25,"exact",quote=q,qloc="methods",sw="STATISTICA 10",avail="Table S1 in File S1 (supplement)",notes="p = 0.0002; counts per group in Table S1 only")
# ---- 424
P(424,"medicine (radiology, thyroid)","counts",24,24,"Tables 1-2 chi-square (footnote a); Tables 3-4 no footnote: chi-square or Fisher (unspecified)")
qm="Categorical data were compared using the chi-square or Fisher exact test, expressed as numbers (%)."
qa=qm+"|a: analyzed by the χ 2 test."
for nm,c,p in [("sex female / male",[[238,62],[107,40]],"0.121"),("Hashimoto's thyroiditis yes / no",[[76,224],[40,107]],"0.671"),("side left / right / isthmus",[[156,138,6],[64,75,8]],"0.058"),("nodule pathology benign / malignant",[[139,161],[71,76]],"0.696")]:
    R(424,"contingency_2xk",f"chi-square test, {nm}, training vs validation set",c,p,"asymptotic","table 1, exact",notes=f"rows: training (300) / validation (147); columns: {nm.split(' ',1)[1] if ' ' in nm else nm}",quote=qa,qloc="methods|table footnote",sw="R 3.6.3; SPSS 25.0")
for nm,c,p in [("sex male / female",[[28,111],[34,127]],"0.835"),("Hashimoto's thyroiditis yes / no",[[32,107],[44,117]],"0.392"),("side left / right / isthmus",[[69,68,2],[87,70,4]],"0.551")]:
    R(424,"contingency_2xk",f"chi-square test, {nm}, benign vs malignant (training set)",c,p,"asymptotic","table 2, exact",notes="rows: benign (139) / malignant (161); columns: levels as named",quote=qa,qloc="methods|table footnote",sw="R 3.6.3; SPSS 25.0")
for tab,items in [(3,[("echogenicity hyper-/isoechoic / hypoechoic",[[8,131],[1,160]],"0.026"),("internal composition solid / mixed",[[87,52],[159,2]],"<0.001"),("homogeneity homogeneous / heterogeneous",[[10,129],[10,151]],"0.734"),("aspect ratio >1 yes / no",[[18,121],[85,76]],"<0.001"),("shape regular / irregular",[[107,32],[31,130]],"<0.001"),("margin well- / ill-defined",[[125,14],[88,73]],"<0.001"),("calcification none / macro / micro",[[114,14,11],[79,17,65]],"<0.001"),("vascularity 0 / I / II / III",[[15,23,29,72],[30,73,24,34]],"<0.001"),("elastography score 0-4",[[5,11,101,18,4],[0,1,26,75,59]],"<0.001")]),
                  (4,[("enhanced intensity high / equal / low / none",[[73,32,32,2],[17,44,100,0]],"<0.001"),("texture of enhancement homogeneous / heterogeneous",[[25,114],[33,128]],"0.583"),("echo-free area yes / no",[[75,64],[20,141]],"<0.001"),("ring enhancement yes / no",[[93,46],[7,154]],"<0.001"),("wash-in fast / slow",[[65,74],[29,132]],"<0.001"),("wash-out fast / slow",[[19,120],[37,124]],"0.039"),("margin after enhancement clear / unclear",[[107,32],[45,116]],"<0.001"),("centripetal enhancement yes / no",[[75,64],[80,81]],"0.461")])]:
    for nm,c,p in items:
        R(424,"contingency_2xk",f"chi-square or Fisher exact test (not stated per row), {nm}, benign vs malignant (training set)",c,p,"unspecified",f"table {tab}, exact",notes="rows: benign (139) / malignant (161); columns: levels as named",quote=qm,qloc="methods",sw="R 3.6.3; SPSS 25.0")
# ---- 425
P(425,"medicine (cardiology, endocrinology)","counts",27,26,"Tables 1-2 categorical rows, unmatched and propensity-matched cohorts; printed p equal Pearson chi-square without correction (checked on sex, ARB, LVH); Table 4 LVH before vs after adrenalectomy is paired (McNemar), not recorded")
q="Categorical variables were presented as counts and percentages and were compared using the McNemar test. Equality of two proportions was assessed using the Pearson chi-square test."
for coh,n1,n2,items in [("unmatched",304,271,[("male sex",132,146,"0.012"),("ACEI",14,4,"0.031"),("ARB",119,145,"0.001"),("alpha-blocker",74,27,"< 0.001"),("beta-blocker",120,81,"0.016"),("CCB",217,167,"0.013"),("vasodilator",18,15,"0.843"),("diuretics",31,26,"0.809")]),
                        ("propensity-matched",213,213,[("male sex",102,107,"0.628"),("ACEI",10,4,"0.103"),("ARB",73,130,"< 0.001"),("alpha-blocker",48,25,"0.003"),("beta-blocker",71,63,"0.404"),("CCB",146,142,"0.679"),("vasodilator",9,13,"0.381"),("diuretics",19,24,"0.421")])]:
    for nm,a,b,p in items:
        R(425,"contingency_2xk",f"Pearson chi-square test (McNemar also named), {nm}, primary aldosteronism vs essential hypertension, {coh} (2x2)",[[a,n1-a],[b,n2-b]],p,"asymptotic","table 1, derived: no = group n minus yes",notes=f"rows: PA (n={n1}) / EH (n={n2}); columns: yes / no",quote=q,qloc="methods",sw="SPSS")
for coh,n1,n2,items in [("unmatched",292,255,[("LVH",199,114,"<0.001"),("concentric hypertrophy vs other geometry",165,95,"<0.001"),("eccentric hypertrophy vs other",34,19,"0.098"),("concentric remodeling vs other",60,85,"0.001"),("normal geometry vs other",33,56,"0.001")]),
                        ("propensity-matched",202,204,[("LVH",130,90,"<0.001"),("concentric hypertrophy vs other geometry",109,72,"<0.001"),("eccentric hypertrophy vs other",21,18,"0.591"),("concentric remodeling vs other",45,67,"0.017"),("normal geometry vs other",27,47,"0.012")])]:
    for nm,a,b,p in items:
        R(425,"contingency_2xk",f"Pearson chi-square test (McNemar also named), {nm}, primary aldosteronism vs essential hypertension, {coh} (2x2)",[[a,n1-a],[b,n2-b]],p,"asymptotic",f"table 2, rebuilt: denominators {n1} and {n2} from the printed percentages (199 (68.2%), 114 (44.7%) / 130 (64.4%), 90 (44.1%))" if coh=="unmatched" else "table 2, rebuilt: denominators 202 and 204 from the printed percentages",rec="echocardiographic data missing for some patients; denominators from n and %",notes=f"rows: PA / EH; columns: yes / no",quote=q,qloc="methods",sw="SPSS")
# ---- 426
P(426,"medicine (infectious disease, COVID-19)","counts",30,15,"Table 4 unweighted HCQ-AZ vs no HCQ-AZ: only %, counts rebuilt from % (unique integers that sum to the Table 1 totals); 14 propensity-weighted tests not counts; 6-week mortality ITT from Table 1 deaths (93 of 239); per-protocol mortality not recorded (denominators not printed)")
q="We used the Wilcoxon Mann Whitney test, Student’s t -test, χ 2 test, or Fisher’s exact test to compare differences between groups of patients where appropriate."
qf=q+"|Note : *Chi-square/Fisher’s exact or Student’s t -test where appropriate."
for nm,a,b,p in [("men",696,458,"0.876"),("hypertension",512,444,"<0.001"),("diabetes mellitus",330,241,"0.176"),("cancer disease",143,103,"0.489"),("chronic respiratory diseases",206,187,"0.001"),("chronic heart diseases",221,299,"<0.001"),("obesity",291,204,"0.476"),("hypothyroidism",107,103,"0.004"),("asthma",93,66,"0.655"),("other inflammatory disease",49,48,"0.047"),("zinc",726,576,"<0.001"),("corticosteroids",252,278,"<0.001")]:
    R(426,"contingency_2xk",f"chi-square or Fisher's exact test (not stated per row), {nm}, HCQ-AZ vs no HCQ-AZ, unweighted (2x2)",[[a,1270-a],[b,841-b]],p,"unspecified","rebuilt from percentages of table 4 (unweighted) and the totals of table 1",rec="% of 1270 and 841 (one decimal); the integer pair that gives both % and sums to the Table 1 total is unique",notes="rows: HCQ-AZ (1270) / no HCQ-AZ (841); columns: yes / no",quote=qf,qloc="methods|table footnote")
R(426,"contingency_2xk","chi-square or Fisher's exact test (not stated per row), NEWS score 0-4 / 5-6 / >6, HCQ-AZ vs no HCQ-AZ, unweighted (2x3)",[[487,353,430],[248,227,366]],"<0.001","unspecified","rebuilt from percentages of table 4 (unweighted) and the totals of table 1",rec="% of 1270 and 841; unique integer pairs that sum to the Table 1 totals 735, 580, 796",notes="rows: HCQ-AZ / no HCQ-AZ; columns: NEWS 0-4, 5-6, >6",quote=qf,qloc="methods|table footnote")
R(426,"contingency_2xk","test not stated per comparison (chi-square or Fisher named in methods), six-week mortality, HCQ-AZ vs other regimens, intention to treat (2x2)",[[93,1177],[146,695]],"< 0.001","unspecified","table 1 (deaths treated with HCQ-AZ = 93 of 239) and text (7.3% versus 17.4%), derived",notes="rows: HCQ-AZ (1270) / no HCQ-AZ (841); columns: died / alive; 93/1270 = 7.3%, 146/841 = 17.4%",quote=q,qloc="methods")
P(427,"nutrition (survey epidemiology, NHANES)","no_counts","~15",0,"NHANES survey; Rao-Scott modified chi-square (design-based) on categorical variables; raw and weighted frequencies printed; survey-weighted tests, no sizes rows (as ranks 131, 156, 171)")
P(428,"management (supply chain)","not_counts",0,0,"one-sample KS only as normality test of questionnaire constructs; chi-square only as CFA fit")
# ---- 429
P(429,"medicine (cardiology)","counts",57,56,"Table 1 before and after PS matching, Table 2 secondary outcomes (Pearson chi-square, Fisher where marked *); primary outcomes by Cox; HbA1c >= 9% before matching not recorded (denominators 347-351 / 108-111 not unique)")
qc="Pearson's chi-squared test was used to compare categorical variables between the two study groups (i.e., SGLT2 users vs. non-users), while Student's t -test and Mann–Whitney U -test were, respectively, applied to compare normally distributed continuous variables and skewed continuous variables between the groups."
qf="* p -value obtained using Fisher's exact test."
def r429(tab,coh,n1,n2,nm,a,b,p):
    fisher=p.endswith("*")
    R(429,"contingency_2xk",("Fisher's exact test" if fisher else "Pearson's chi-squared test")+f", {nm}, SGLT2i users vs non-users, {coh} (2x2)",[[a,n1-a],[b,n2-b]],p,"exact" if fisher else "asymptotic",f"table {tab}, derived: no = group n minus yes",notes=f"rows: users (n={n1}) / non-users (n={n2}); columns: yes / no",quote=qf if fisher else qc,qloc="table footnote" if fisher else "methods")
for coh,n1,n2,items in [("before PS matching",353,112,[("male gender",335,96,"0.001"),("Asian ancestry",251,85,"0.324"),("smoking",151,40,"0.186"),("STEMI",212,92,"<0.001"),("NSTEMI",131,20,"<0.001"),("PCI",279,79,"0.063"),("hypertension",175,57,"0.808"),("CKD",12,11,"0.006"),("CAD",77,25,"0.910"),("atrial fibrillation",4,2,"0.594"),("ejection fraction <= 30%",45,28,"0.002"),("new mitral regurgitation",116,26,"0.053"),("dual antiplatelet",344,112,"0.088"),("statin",351,112,"0.425"),("beta-blocker",340,111,"0.132"),("ACEi/ARB",302,69,"<0.001"),("sacubitril/valsartan",9,0,"0.122 *"),("aldosterone receptor antagonist",76,9,"0.001"),("ivabradine",11,8,"0.095 *")]),
                        ("after PS matching",78,78,[("male gender",70,69,"0.797"),("Asian ancestry",51,59,"0.160"),("smoking",23,32,"0.131"),("STEMI",54,64,"0.062"),("NSTEMI",23,14,"0.090"),("PCI",56,59,"0.585"),("hypertension",49,43,"0.329"),("CKD",3,4,"1 *"),("CAD",25,15,"0.067"),("atrial fibrillation",1,2,"1 *"),("ejection fraction <= 30%",9,11,"0.632"),("new mitral regurgitation",17,20,"0.572"),("HbA1c >= 9%",23,29,"0.308"),("beta-blocker",78,77,"0.316"),("ACEi/ARB",60,58,"0.709"),("sacubitril/valsartan",2,0,"0.497 *"),("aldosterone receptor antagonist",6,7,"0.772"),("ivabradine",3,4,"1 *")])]:
    for nm,a,b,p in items: r429(1,coh,n1,n2,nm,a,b,p)
for coh,n1,n2,items in [("before PS matching",353,112,[("HF hospitalization at 30 days",1,9,"<0.001 *"),("all-cause mortality at 30 days",3,0,"1 *"),("ACS at 30 days",4,4,"1 *"),("stroke at 30 days",1,3,"0.045 *"),("HF hospitalization at 365 days",11,19,"<0.001"),("all-cause mortality at 365 days",9,0,"0.122 *"),("ACS at 365 days",19,9,"0.304"),("stroke at 365 days",2,5,"0.010 *"),("atrial fibrillation at 365 days",1,3,"0.045 *")]),
                        ("after PS matching",78,78,[("HF hospitalization at 30 days",0,6,"0.028 *"),("all-cause mortality at 30 days",2,0,"0.497 *"),("ACS at 30 days",2,2,"1 *"),("stroke at 30 days",1,2,"1 *"),("HF hospitalization at 365 days",5,13,"0.044"),("all-cause mortality at 365 days",3,0,"0.245 *"),("ACS at 365 days",8,5,"0.384"),("stroke at 365 days",1,3,"0.620 *"),("atrial fibrillation at 365 days",1,1,"1 *")])]:
    for nm,a,b,p in items: r429(2,coh,n1,n2,nm,a,b,p)
P(430,"chemistry (crystallography)","not_counts",0,0,"crystal structure report; goodness of fit S of refinement only")
P(431,"medicine (nephrology, transplantation)","no_counts",1,0,"chi-square / Fisher named; interviewed vs noninterviewed comparison (White 93% vs 75%, P = 0.037) only in supplementary Table S4; group sizes not in the main text, no sizes row")
P(432,"medicine (infectious disease)","not_counts",0,0,"conference abstract; univariate and multivariable logistic regression, no named test on counts")
P(433,"biomedical research (spinal cord injury, mice)","no_counts",1,0,"Mann-Whitney on BMS locomotor scores (ordinal 0-9) shown in a figure only; per-level counts and n per group not printed; no sizes row")
P(434,"biomedical research (lymphoma, mice)","not_counts",0,0,"no test on counts in the text")
P(435,"ecology (stream ecosystems)","not_counts",0,0,"Kruskal-Wallis on feeding time (continuous); Fisher's C of SEM")
P(436,"biomedical research (cell biology)","not_counts",0,0,"Mann-Whitney on cell measurements")
# ---- 437
P(437,"public health (college students, lifestyle)","counts",6,6,"Table 2 chi-square across 3 latent profiles; smoking 'No' of Moderate printed 478 (97.3%), with 13 yes this exceeds n = 478; recorded 465 (n minus yes)")
q="Chi-square (χ²) tests and one-way ANOVA were applied to compare sociodemographic and lifestyle variables across profiles."
for nm,c,p,st,src,nt in [("sex female / male",[[299,320,204],[221,158,138]],"0.007","χ2=9.984","table 2, exact",""),
  ("family monthly income <2000 / 2000-5000 / >5000",[[297,293,234],[189,165,98],[34,20,10]],"0.007","χ2=14.236","table 2, exact",""),
  ("only child yes / no",[[55,52,35],[465,426,307]],"0.957","χ2=0.088","table 2, exact",""),
  ("residence urban / rural",[[99,82,63],[421,396,279]],"0.738","χ2=0.607","table 2, exact",""),
  ("smoking yes / no",[[10,13,17],[510,465,325]],"0.033","χ2=6.798","table 2, derived: Moderate no = 478 - 13 (printed 478)","; the printed 'No' of Moderate (478, 97.3%) is the group n; 97.3% fits 465"),
  ("alcohol use yes / no",[[12,13,18],[508,465,324]],"0.041","χ2=6.375","table 2, exact","")]:
    R(437,"contingency_2xk" if len(c)==2 else "contingency_rxc",f"chi-square test, {nm}, across lifestyle profiles (active, moderate, negative)",c,p,"asymptotic",src,stat=st,notes="rows: levels; columns: active (520), moderate (478), negative (342)"+nt,quote=q,qloc="methods")
P(438,"chemistry (crystallography)","not_counts",0,0,"crystal structure report; goodness of fit S of refinement only")
P(439,"veterinary medicine (equine)","not_counts",0,0,"t-test / Mann-Whitney on vessel responses (continuous)")
# ---- 440
P(440,"medicine (critical care, health economics)","counts",6,6,"Table 2 chi-square across main diagnosis (cardiac, respiratory, other); counts printed with thousand separators")
q="A one-way analysis of variance test and chi-square test were used for continuous and categorical variables, respectively, to compare characteristics based on the main diagnosis at ECMO support."
N=[3566,658,1820]
for nm,c,p,src in [("male sex",[[2435,436,1157],[3566-2435,658-436,1820-1157]],"0.002","table 2, derived: female = group n minus male"),
  ("residence urban / rural",[[1725,299,716],[1841,359,1104]],"<0.001","table 2, exact"),
  ("year of ECMO support (2005-08, 2009-12, 2013-15, 2016-18)",[[395,8,89],[761,81,327],[980,200,604],[1430,369,800]],"<0.001","table 2, exact"),
  ("annual income level Q1-Q4",[[858,184,439],[682,138,346],[868,148,452],[1158,188,583]],"0.206","table 2, exact"),
  ("annual case volume Q1-Q4",[[818,189,187],[974,138,234],[996,178,688],[778,153,711]],"<0.001","table 2, exact"),
  ("follow up after discharge (same hospital, transfer, home)",[[1814,406,828],[152,27,51],[1600,225,941]],"<0.001","table 2, exact")]:
    R(440,"contingency_2xk" if len(c)==2 else "contingency_rxc",f"chi-square test, {nm}, by main diagnosis (cardiac, respiratory, other)",c,p,"asymptotic",src,notes="rows: levels; columns: cardiac (3,566), respiratory (658), other (1,820)",quote=q,qloc="methods")
# ---- 441
P(441,"medicine (cardiology, cardiogenic shock)","counts",32,32,"Tables 1-4 and 8, non-TTP vs TTP (and non-AMI vs AMI); chi-squared or Fisher not stated per row; smoking 'never' derived as n minus active minus ex; some printed p look inconsistent (diabetes 28.1% vs 30.4%, p = 0.01)")
q="Categorical variables were depicted as absolute numbers with percentages and Chi-squared or Fisher’s exact test were used for comparison."
t="Chi-squared or Fisher's exact test (not stated per row), "
def r441(tab,grp,n1,n2,nm,c,p,src=None):
    if len(c)==2 and not isinstance(c[0],list):
        a,b=c; c=[[a,n1-a],[b,n2-b]]; src=src or f"table {tab}, derived: no = group n minus yes"; o="columns: yes / no"
    else:
        src=src or f"table {tab}, exact"; o="columns: levels as named"
    R(441,"contingency_2xk",t+f"{nm}, {grp} (2x{len(c[0])})",c,p,"unspecified",src,notes=f"rows: {grp.split(' vs ')[0]} (n={n1}) / {grp.split(' vs ')[1]} (n={n2}); {o}",quote=q,qloc="methods")
g="non-TTP vs TTP"
r441(1,g,1377,184,"sex female / male",[[367,1010],[55,129]],"0.40")
for nm,a,b,p in [("hypertension",877,137,"< 0.01*"),("diabetes",387,56,"0.01*"),("hyperlipidemia",594,74,"0.07")]: r441(1,g,1377,184,nm,(a,b),p)
r441(1,g,1377,184,"smoking active / ex / never",[[289,293,795],[43,26,115]],"0.10",src="table 1, derived: never = n minus active minus ex")
for nm,a,b,p in [("positive family history",231,18,"0.03*"),("history of PCI or CABG",395,44,"0.21"),("chronic dialysis before admission",48,9,"0.16")]: r441(1,g,1377,184,nm,(a,b),p)
r441(1,g,1377,184,"SCAI stage A-E at admission",[[11,53,395,256,662],[2,5,49,30,98]],"0.77")
r441(2,g,1377,184,"etiology of cardiogenic shock (MI, cardiomyopathy, arrhythmia, intoxication, myocarditis, other, unknown, valvular)",[[663,242,138,7,25,172,7,123],[109,8,21,2,8,13,2,21]],"< 0.01*")
g="AMI-CS non-TTP vs AMI-CS TTP"
r441(3,g,689,83,"sex female / male",[[167,522],[20,63]],"1.00")
r441(3,g,689,83,"etiology NSTEMI / STEMI",[[291,398],[40,43]],"0.36")
for nm,a,b,p in [("hypertension",475,65,"0.20"),("diabetes",215,29,"0.66"),("hyperlipidemia",319,32,"0.32")]: r441(3,g,689,83,nm,(a,b),p)
r441(3,g,689,83,"smoking active / ex / never",[[190,119,380],[26,10,47]],"0.53",src="table 3, derived: never = n minus active minus ex")
for nm,a,b,p in [("positive family history",111,5,"0.05"),("history of PCI or CABG",200,23,"0.90"),("chronic dialysis before admission",19,3,"0.37")]: r441(3,g,689,83,nm,(a,b),p)
r441(3,g,689,83,"SCAI stage A-E at admission",[[7,28,160,118,376],[1,1,20,11,50]],"0.60")
r441(3,g,689,83,"culprit lesion (LAD, LCx, LM, RCA, unknown)",[[326,100,94,133,36],[32,12,5,31,3]],"< 0.01*")
g="non-AMI-CS non-TTP vs non-AMI-CS TTP"
r441(4,g,714,75,"sex female / male",[[205,509],[30,45]],"0.06")
r441(4,g,714,75,"etiology (cardiomyopathy, arrhythmia, intoxication, myocarditis, valvular, other, unknown)",[[242,138,7,25,123,172,7],[8,21,2,8,21,13,2]],"< 0.01*")
for nm,a,b,p in [("hypertension",423,51,"0.05"),("diabetes",177,22,"< 0.01*"),("hyperlipidemia",289,28,"0.30")]: r441(4,g,714,75,nm,(a,b),p)
r441(4,g,714,75,"smoking active / ex / never",[[108,179,427],[8,11,56]],"0.02*",src="table 4, derived: never = n minus active minus ex")
for nm,a,b,p in [("positive family history",124,9,"0.33"),("history of PCI or CABG",202,14,"0.10"),("chronic dialysis before admission",29,6,"0.23")]: r441(4,g,714,75,nm,(a,b),p)
r441(4,g,714,75,"SCAI stage A-E at admission",[[4,26,239,144,299],[1,3,23,13,35]],"0.89")
R(441,"contingency_2xk",t+"reason for TTP explantation (absence of bradycardia, death, pacemaker, ICD, unknown), non-AMI-CS-TTP vs AMI-CS-TTP (2x5)",[[37,23,29,11,1],[37,34,9,3,0]],"< 0.01*","unspecified","table 8, exact",notes="rows: non-AMI-CS-TTP (101) / AMI-CS-TTP (83); columns: reasons",quote=q,qloc="methods")
P(442,"chemistry (crystallography)","not_counts",0,0,"crystal structure report; goodness of fit S of refinement only")
# ---- 443
P(443,"medicine (endocrinology, hematology)","counts",3,3,"Table 2 glucose readings in ranges, GT vs SOC (readings, not patients: clustered data); Table 1 counts without p; text gives P < 0.001 for the target range, Table 2 gives 0.017")
q="Comparative analysis and significance testing were carried out using the Mann–Whitney U ‐test and χ 2 ‐test."
for nm,a,b,p,nt in [("hypoglycemia (<70 mg/dL)",3,2,"0.120",""),("target PG (70-180 mg/dL)",248,614,"0.017","; text gives P < 0.001 for this comparison"),("hyperglycemia (>180 mg/dL)",113,404,"0.010","")]:
    R(443,"contingency_2xk",f"chi-square test (Mann-Whitney and chi-square named), PG values in {nm}, GT vs SOC (2x2)",[[a,364-a],[b,1020-b]],p,"asymptotic","table 2, derived: other = total values minus n",notes="rows: GT (364 values) / SOC (1020 values); columns: in range / not; values are repeated readings of 5 patients per group"+nt,quote=q,qloc="methods",sw="SPSS 22.0")
P(444,"bioinformatics (oncology)","not_counts",0,0,"Wilcoxon on continuous expression scores")
# ---- 445
P(445,"medicine (gastric surgery)","counts",15,15,"Tables 1-2 chi-square, OGR (15) vs LGR (23); pStage IIIC column (0/0) dropped; type of complication among patients with complications")
q="Categorical variables were assessed using Chi square method."
for tab,nm,c,p in [(1,"sex male / female",[[14,1],[19,4]],".339"),(1,"initial gastric disease cancer / benign",[[10,5],[17,6]],".630"),(1,"type of initial gastrectomy DG / PG / PPG",[[13,2,0],[19,3,1]],".715"),
  (1,"reconstruction of initial operation B-I / B-II / R-Y / EG / other",[[11,2,0,2,0],[14,3,2,2,2]],".556"),(1,"approach of initial operation open / laparoscopic",[[15,0],[12,11]],".002"),
  (1,"symptom at diagnosis yes / no",[[6,9],[7,16]],".543"),(1,"location anastomosis involved / non-anastomosis",[[3,12],[7,16]],".475"),(1,"histology differentiated / undifferentiated",[[5,10],[14,9]],".097"),
  (1,"pStage UICC8th IA / IB / IIA / IIB / IIIA / IIIB / IV (IIIC 0/0 dropped)",[[3,2,4,3,1,1,1],[11,7,1,1,1,0,2]],".114"),(1,"curability R0 / R1 / R2",[[13,2,0],[21,1,1]],".449"),
  (2,"total / subtotal gastrectomy",[[14,1],[20,3]],".531"),(2,"splenectomy yes / no",[[4,11],[0,23]],".009"),(2,"postoperative complication (all grade) yes / no",[[6,9],[5,18]],".225"),(2,"postoperative complication (CD>=III) yes / no",[[3,12],[1,22]],".124"),
  (2,"type of complication (ileus, pancreatic fistula, SSI, Roux-en-Y stasis, anastomotic stenosis, pneumonia, cerebral infarction), patients with complications",[[1,2,2,1,0,0,0],[1,0,0,0,1,2,1]],".147")]:
    src=f"table {tab}, exact" if "complication (" not in nm else f"table {tab}, derived: no = group n minus yes"
    R(445,"contingency_2xk",f"chi-square test, {nm}, OGR vs LGR",c,p,"asymptotic",src,notes="rows: OGR (15) / LGR (23); columns: levels as named",quote=q,qloc="methods",sw="JMP Pro 14.1")
P(446,"medicine (cardiac electrophysiology)","not_counts",0,0,"no named test on counts")
P(447,"microbiology (mouse infection model)","not_counts",0,0,"t-test / Mann-Whitney on CFU and measurements")
# ---- 448
P(448,"medicine (cardiology, echocardiography)","counts",9,7,"Table 1 gives only % of LVR (26) and non-LVR (109) with NS; counts rebuilt from % (unique integers); LAD as IRA 57.4% of 109 fits no integer, not recorded; antiplatelets and statins 100% vs 100% (no test)")
q="Fisher's exact test or the chi-squared test was used to compare categorical variables."
for nm,a,b in [("male sex",23,97),("hypertension",12,46),("diabetes",11,29),("smoking",22,98),("multivessel disease",12,54),("ACEI/ARB",26,104),("beta-blockers",26,104)]:
    R(448,"contingency_2xk",f"Fisher's exact test or chi-squared test (not stated per row), {nm}, LVR vs non-LVR (2x2)",[[a,26-a],[b,109-b]],"NS","unspecified","rebuilt from percentages of table 1",rec="% of 26 and 109 (one decimal); each % fits one integer only",sig="false",notes="rows: LVR (26) / non-LVR (109); columns: yes / no; NS = p > 0.05 (footnote)",quote=q,qloc="methods",sw="IBM SPSS 21.0")
P(446,"medicine (cardiac electrophysiology)","not_counts",0,0,"Mann-Whitney on bubble volumes (continuous)") if False else None
# ---- 449
P(449,"medicine (allergy, environmental health)","counts",19,19,"Table 1, HS (24) vs AR (26); Pearson chi-square or Fisher not stated per row; the table footnote swaps the tests ('chi-square test for continuous variables')")
q="The differences between the two groups of AR and HS subjects were evaluated through Pearson’s chi-square test or Fisher’s exact test for categorical data, or t -test or the Mann–Whitney U-test for continuous variables, as appropriate."
t="Pearson's chi-square or Fisher's exact test (not stated per row), "
def r449(nm,c,p,src="table 1, exact"):
    if not isinstance(c[0],list): a,b=c; c=[[a,24-a],[b,26-b]]; src="table 1, derived: no = group n minus yes"
    R(449,"contingency_2xk",t+f"{nm}, HS controls vs AR cases (2x{len(c[0])})",c,p,"unspecified",src,notes="rows: HS (24) / AR (26); columns: levels or yes / no",quote=q,qloc="methods",sw="SAS 9.4; R 4.0.2")
r449("gender males / females",[[13,11],[13,13]],"0.768")
r449("smoking yes / no",[[9,15],[10,16]],"0.944")
r449("residential area city / small town / suburbs",[[12,8,4],[15,3,8]],"0.145")
r449("education less than high school / high school or university",[[4,20],[1,25]],"0.182")
r449("children yes / no",[[12,11],[14,12]],"0.908")
r449("occupation employed / unemployed or retired",[[21,3],[24,2]],"0.571")
for nm,a,b,p in [("usage of disinfectants",11,15,"0.402"),("surface cleaning",7,14,"0.077"),("clothing cleaning",4,8,"0.243"),("fruit and vegetable cleaning",3,0,"0.103")]: r449(nm,(a,b),p)
r449("frequency of disinfectant use never / rarely / often / habitually",[[13,3,1,7],[10,4,5,7]],"0.408")
r449("pets",(7,6),"0.624")
r449("pet type dog / cat / rabbit (pet owners)",[[2,4,1],[5,1,0]],"0.225")
for nm,a,b,p in [("allergen grass pollens",0,17,"<0.001"),("allergen compositae",2,11,"0.006"),("allergen cat/dog",0,3,"0.236"),("allergen moulds",0,5,"0.051"),("allergen birch pollen",0,14,"<0.001"),("allergen house dust mite",1,13,"<0.001")]: r449(nm,(a,b),p)
P(450,"ecology (freshwater plants)","not_counts",0,0,"Scheirer-Ray-Hare and Wilcoxon on biomass (continuous)")
# ---- 451
P(451,"microbiology (antimicrobial resistance)","counts","~45",26,"Table 3 resistant isolates by year (2019, 2020, 2021) and by CRPA vs CNPA for 13 antibiotics (Pearson chi-square); the bottom row P compares antibiotics on the same isolates (paired), not recorded; figure comparisons (respiratory vs other sources, STs) have no printed counts")
q="The antimicrobial rates of PA in different groups was compared using Pearson's chi-square test."
ab=[("piperacillin (PIP)",6,18,11,"0.0475",28,7,"<0.0001"),("ceftazidime (CAZ)",2,10,9,"0.0723",17,4,"0.0002"),("cefepime (FEP)",4,12,5,"0.0805",16,5,"0.0008"),("aztreonam (ATM)",14,22,9,"0.0374",32,13,"<0.0001"),
 ("imipenem (IMP)",19,32,13,"0.0027",64,0,"<0.0001"),("meropenem (MEM)",15,29,13,"0.0085",57,0,"<0.0001"),("ticarcillin/clavulanic acid (TCC)",21,28,21,"0.5372",47,23,"<0.0001"),("piperacillin/tazobactam (TZP)",3,4,4,"0.5969",8,3,"0.0718"),
 ("amikacin (AMK)",0,3,2,"0.2784",5,0,"0.0119"),("gentamicin (GEN)",3,10,4,"0.0989",15,2,"<0.0001"),("tobramycin (TOB)",1,4,2,"0.0910",5,2,"0.1313"),("ciprofloxacin (CIP)",8,18,7,"0.0336",21,12,"0.0059"),("levofloxacin (LVX)",20,28,11,"0.0066",43,16,"<0.0001")]
for nm,a,b,c,p1,d,e,p2 in ab:
    R(451,"contingency_2xk",f"Pearson's chi-square test, resistance to {nm} by year 2019 / 2020 / 2021 (2x3)",[[a,b,c],[52-a,59-b,56-c]],p1,"asymptotic","table 3, derived: not resistant = year n minus resistant",notes="rows: resistant / not; columns: 2019 (52), 2020 (59), 2021 (56)",quote=q,qloc="methods",sw="GraphPad Prism")
for nm,a,b,c,p1,d,e,p2 in ab:
    R(451,"contingency_2xk",f"Pearson's chi-square test, resistance to {nm}, CRPA vs CNPA (2x2)",[[d,70-d],[e,97-e]],p2,"asymptotic","table 3, derived: not resistant = group n minus resistant",notes="rows: CRPA (70) / CNPA (97); columns: resistant / not"+("; CRPA is defined by IMP or MEM resistance" if "penem" in nm else ""),quote=q,qloc="methods",sw="GraphPad Prism")
# ---- 452
P(452,"medicine (reproductive surgery)","counts",27,23,"Tables 1-4 chi-square (Yates or Fisher where marked); Table 2 compares the same patients before and after surgery (paired data, tested as independent); CMH tests (Table 5) not in scope")
qm="Measurement data were compared by two independent-sample t test while categorical variables were compared by χ 2 test."
def r452(tab,nm,c,p,st,kind,grp,fn):
    tr={"c":"χ2 test","y":"χ2 test with Yates's correction for continuity","f":"Fisher's exact test"}[kind]
    R(452,"contingency_2xk",f"{tr}, {nm}, {grp} (2x{len(c[0])})",c,p,"exact" if kind=="f" else "asymptotic",f"table {tab}, derived: no = n minus yes" if len(c[0])==2 else f"table {tab}, exact",stat=st,notes=f"rows: {grp.split(' vs ')[0]} / {grp.split(' vs ')[1]}",quote=qm+("|"+fn if fn else ""),qloc="methods"+("|table footnote" if fn else ""),sw="SPSS 24.0")
g="congenital vs acquired"
r452(1,"previously pregnant patients yes / no",[[13,33],[64,1]],"< 0.001 *","χ2 = 62.475","c",g,"")
r452(1,"spontaneous miscarriage among previous pregnancies (yes / no)",[[9,4],[57,75]],"0.072","χ2 = 3.238","c",g,"")
r452(1,"live birth among previous pregnancies (yes / no)",[[3,10],[15,117]],"0.435","χ2 = 0.610","y",g,"a Yates's correction for continuity")
r452(1,"hypomenorrhea yes / no",[[4,42],[28,37]],"< 0.001 *","χ2 = 15.519","c",g,"")
r452(1,"imaging diagnosis HSG / ultrasonography / both",[[5,3,0],[12,20,3]],"< 0.001 *","χ2 = 15.084","c",g,"")
r452(1,"additional infertility factors (ovulatory, tubal, male, age, multiple), patients with factors",[[1,20,0,2,14],[0,20,1,18,17]],"0.006* c","χ2 = 12.262","f",g,"b Fisher's exact test, c Comparing constituent ratio")
g2="preoperative vs postoperative"
r452(2,"congenital group: pregnancy patients yes / no",[[13,33],[40,6]],"< 0.001 *","32.447","c",g2,"")
r452(2,"congenital group: live birth / spontaneous miscarriage",[[3,9],[35,9]],"0.001 *b","10.482","y",g2,"b Yate's correction for continuity")
r452(2,"acquired group: pregnancy patients yes / no",[[64,1],[47,18]],"< 0.001 *","17.814","c",g2,"")
r452(2,"acquired group: live birth / spontaneous miscarriage",[[15,57],[35,12]],"< 0.001 *","33.578","c",g2,"")
r452(3,"pregnancy patients yes / no",[[40,6],[47,18]],"0.065","3.411","c",g,"")
r452(3,"mode of conception spontaneous / ART",[[15,30],[29,23]],"0.027*","4.899","c",g,"")
r452(3,"pregnancy outcome spontaneous miscarriage / live birth",[[9,35],[12,35]],"0.566","0.330","c",g,"")
r452(3,"conception mode of live birth spontaneous / ART",[[13,22],[16,19]],"0.467","0.530","c",g,"")
r452(3,"mode of delivery cesarean / vaginal",[[22,13],[21,14]],"0.806","0.060","c",g,"")
g3="age <= 35 vs > 35 yrs"
r452(4,"congenital group: pregnancy patients yes / no",[[35,6],[5,0]],"1.000 a","","f",g3,"a Fisher's exact test")
r452(4,"congenital group: mode of conception spontaneous / ART",[[15,25],[0,5]],"0.24 b","1.378","y",g3,"b Yate's correction for continuity")
r452(4,"congenital group: live birth / spontaneous miscarriage",[[31,8],[4,1]],"1.000 b","0","y",g3,"b Yate's correction for continuity")
r452(4,"congenital group: conception mode of live birth spontaneous / ART",[[13,18],[0,4]],"0.274 a","","f",g3,"a Fisher's exact test")
r452(4,"acquired group: pregnancy patients yes / no",[[34,9],[13,9]],"0.089","2.901","c",g3,"")
r452(4,"acquired group: mode of conception spontaneous / ART",[[21,17],[8,6]],"0.904","0.015","c",g3,"")
r452(4,"acquired group: live birth / spontaneous miscarriage",[[26,7],[9,5]],"0.498 b","0.458","y",g3,"b Yate's correction for continuity")
r452(4,"acquired group: conception mode of live birth spontaneous / ART",[[12,14],[4,5]],"1.000 a","","f",g3,"a Fisher's exact test")
P(453,"dentistry (dental materials)","not_counts",0,0,"KS normality test and tests on bond strength (continuous)")
P(454,"genetics (meiotic recombination, yeast)","no_counts",8,0,"Fisher exact tests of recombination rate difference per hotspot (CO counts in 10 kb windows not printed); KS test on inter-CO distances (continuous, vs gamma); no sizes rows (n not stated)")
P(455,"oncology (breast cancer genomics)","no_counts",2,0,"Fisher tests of PIK3CA variants vs PR (P = .039) and ER (P = .44); counts per status only in figures; 2 sizes rows with n = 36 tumours (26 mixed + 10 pure DCIS) as an assumption")
q="Fisher's exact tests were performed to test whether there was any statistically significant association between variants in genes and ER or PR status."
SZ(455,"contingency_2xk","Fisher's exact test, PIK3CA variant by PR status",2,2,36,"exact",quote=q,qloc="methods",notes="P = .039; n = 36 tumours assumed")
SZ(455,"contingency_2xk","Fisher's exact test, PIK3CA variant by ER status",2,2,36,"exact",quote=q,qloc="methods",notes="P = .44; n = 36 tumours assumed")
# ---- 456
P(456,"medicine (immunology, crossover RCT)","counts",15,14,"crossover trial: the same patients in both arms (paired data), but proportions compared by chi-squared tests as independent groups; Tables 2-4 and headache (text, rebuilt from %); AE intensity (p = 0.002) not recorded (% do not fit the related-AE counts)")
q2="Primary outcome measures in the intention to treat (ITT) and the per-protocol set (PPS). Chi-squared tests or Mann-Whitney U tests were used accordingly to calculate the p values; no significant differences were found"
q3="Secondary outcome measures in the intention to treat (ITT) and the per-protocol set (PPS). Chi-squared tests or Mann-Whitney U tests were used accordingly to calculate p values"
q4="Chi-squared tests were used to calculate the p values."
def r456(tab,nm,a,n1,b,n2,p,q,src=None,rec=""):
    R(456,"contingency_2xk",f"chi-squared test, {nm}, IRT vs PA (2x2)",[[a,n1-a],[b,n2-b]],p,"asymptotic",src or f"table {tab}, derived: no = n minus yes",rec=rec,notes=f"rows: IRT (n={n1}) / PA (n={n2}); columns: yes / no; crossover: same patients in both arms",quote=q,qloc="table header" if tab!="text" else "table header")
r456(2,"patients with >= 1 infection, ITT",41,58,29,56,"0.09",q2)
r456(2,"patients with >= 1 infection, PPS",40,57,29,54,"0.15",q2)
for nm,a,b,c,d,p1,p2 in [("at least one day off work/school",7,7,6,7,"0.94","0.61"),("at least one fever event",12,13,12,13,"0.71","0.66"),("at least one hospital admission",6,7,5,7,"0.65","0.37")]:
    r456(3,nm+", ITT",a,58,b,56,p1,q3); r456(3,nm+", PPS",c,57,d,54,p2,q3)
for nm,a,b,p in [("any adverse events",46,37,"0.1149"),("any related adverse events",35,15,"0.0003*"),("any serious adverse events",11,7,"0.3437"),("serious adverse events (AE-related)",8,1,"0.0181*"),("serious adverse event (infection-related)",6,7,"0.7128")]:
    r456(4,nm,a,58,b,56,p,"Total numbers and proportions of (serious) adverse events among the patients in the antibiotics and IRT groups. Chi-squared tests were used to calculate the p values.")
R(456,"contingency_2xk","test not named in the sentence (chi-squared for adverse events in Table 4), headache, IRT vs PA (2x2)",[[21,37],[1,55]],"< 0.0001","unspecified","rebuilt from percentages in the text (36.2% of 58, 1.8% of 56)",rec="36.2% of 58 = 21; 1.8% of 56 = 1 (unique integers)",notes="rows: IRT (58) / PA (56); columns: headache yes / no; crossover: same patients",quote="Total numbers and proportions of (serious) adverse events among the patients in the antibiotics and IRT groups. Chi-squared tests were used to calculate the p values.",qloc="table header")
P(457,"biomedical research (neuroimmunology, mice)","not_counts",0,0,"Mann-Whitney on serum cytokine levels (continuous)")
# ---- 458
P(458,"medicine (obstetrics and gynecology, RCT)","counts",3,3,"Tables 1-2 chi-squared over 3 groups (D&C, EVA, MVA)")
q="Student’s t -test and chi-squared test were performed for statistical analysis, and P - values of < 0.05 were considered statistically significant."
N=[121,123,160]
R(458,"contingency_2xk","chi-squared test, pregnancy history primigravida / multigravida, D&C vs EVA vs MVA (2x3)",[[60,63,98],[61,60,62]],"0.1","asymptotic","table 1, exact",notes="rows: primigravida / multigravida; columns: D&C (121), EVA (123), MVA (160)",quote=q,qloc="methods")
for nm,c,p in [("bleeding >= 100 mL",[3,1,1],"0.50"),("incomplete abortion",[3,2,1],"0.61")]:
    R(458,"contingency_2xk",f"chi-squared test, {nm}, D&C vs EVA vs MVA (2x3)",[c,[n-x for n,x in zip(N,c)]],p,"asymptotic","table 2, derived: no = group n minus yes",notes="rows: yes / no; columns: D&C (121), EVA (123), MVA (160)",quote=q,qloc="methods")
P(459,"oncology (head and neck, brachytherapy)","counts_no_result",1,0,"chi-square named for tumor response; response counts printed (CR 20, PR 74, SD 13, PD 6) but no chi-square comparison or result printed; univariate analyses by log-rank")
P(460,"veterinary medicine (nephrology)","not_counts",0,0,"Kruskal-Wallis / KS normality on OTA concentrations (continuous)")
P(461,"oncology (hematology, RCT)","no_counts",14,0,"Table 3 toxicity grades (0-4) compared by Wilcoxon rank-sum, 7 per course; only % grade 3-4 and mean grade printed; one sizes row (k = 5 grades, n = 806 randomised; course 2 n is smaller); response rates compared by odds ratios (test not named)")
SZ(461,"rank_ties","Wilcoxon rank-sum test, toxicity grade (0-4) DA vs DClo, courses 1 and 2 (nausea, oral, diarrhoea, cardiac, AST, ALT, bilirubin)",5,2,806,"unspecified",quote="Toxicity outcomes—tests are by Wilcoxon rank-sum test except for *(log-rank test)",qloc="table header",ntests=14,notes="n = 806 randomised (course 2 fewer); grades 0-4 assumed (WHO/CTC)")
P(462,"public health (food access)","not_counts",0,0,"brief report, mapping; no statistical test on counts")
# ---- 463
P(463,"medicine (andrology, RCT)","counts",12,12,"completion rates (text), Table 1 chi-square (PE/DE typing and severity), Table 4 Fisher (adverse events)")
qc="Chi-square tests were used for comparing categorical variables, such as PE and DE classifications."
qf="Fisher’s exact tests were used to compare the incidence of adverse reactions.|The p -value was calculated using Fisher’s exact test."
R(463,"contingency_2xk","chi-square test, completion of the study, experimental vs active control group (2x2)",[[50,9],[48,11]],"0.628","asymptotic","text, rebuilt: 59 randomised per group from 118 patients and 50 (84.7%), 48 (81.4%)",rec="50/59 = 84.7%, 48/59 = 81.4%; withdrawals 9 and 11 (20 in total)",stat="χ2 = 0.235",notes="rows: experimental / active control; columns: completed / withdrew",quote=qc,qloc="methods")
for nm,c,p in [("PE typing primary / secondary",[[32,18],[29,19]],"0.92"),("DE typing primary / secondary",[[11,39],[14,34]],"0.56"),("PE severity mild / moderate / severe",[[12,24,14],[8,28,12]],"0.93"),("DE severity mild / moderate / severe",[[11,21,18],[10,18,20]],"0.84")]:
    R(463,"contingency_2xk",f"chi-square test, {nm}, experimental vs active control group",c,p,"asymptotic","table 1, exact",notes="rows: experimental (50) / active control (48); columns: levels",quote=qc+"|chi-square tests were used for categorical variables (such as PE typing, DE typing, etc.).",qloc="methods|table footnote")
for nm,a,b,p in [("headaches",2,3,"0.683"),("flushing",1,1,"1.000"),("stuffy nose",1,0,"1.000"),("fatigue",1,2,"0.620"),("nausea and vomiting",1,2,"0.620"),("dyspepsia",1,2,"0.620"),("any adverse event (in total)",7,10,"0.575")]:
    R(463,"contingency_2xk",f"Fisher's exact test, {nm}, experimental vs active control group (2x2)",[[a,50-a],[b,48-b]],p,"exact","table 4, derived: no = group n minus yes",notes="rows: experimental (50) / active control (48); columns: yes / no",quote=qf,qloc="methods|table footnote")
# ---- 464
P(464,"medicine (cardiac surgery)","counts",7,7,"Table 4 complications, no insulin (75) vs insulin (54), chi-square; cardiac arrhythmias and ventilator support have the same counts (5 vs 12) but p 0.01* and 0.016; the * is not explained; MI and early mortality 0 vs 0 (NA)")
q="Mean and standard deviation were computed for quantitative observation and analyzed by independent sample t -test whereas proportion and percentage were computed for complication according to the level of blood glucose and analyzed by Chi-square test."
for nm,a,b,p in [("renal failure",20,25,"0.021"),("cardiac arrhythmias",5,12,"0.01*"),("deep sternal infection",2,0,"0.509"),("multisystem failure",2,1,"0.762"),("ventilator support >24 hours",5,12,"0.016"),("length of stay >3 days",8,17,"0.003*"),("prolonged mechanical ventilation",5,7,"0.225")]:
    R(464,"contingency_2xk",f"Chi-square test, {nm}, no insulin vs insulin intraoperatively (2x2)",[[a,75-a],[b,54-b]],p,"asymptotic","table 4, derived: no = group n minus yes",notes="rows: no insulin (75) / insulin (54); columns: yes / no",quote=q,qloc="methods",sw="SPSS 19")
P(465,"oncology (breast cancer metastasis, cell lines)","no_counts",1,0,"chi-square with Yates correction on transcriptome changes, adrenal vs bone or lung metastasis (p = 0.0001); gene counts per cell line not printed in the main text; no sizes row")
P(466,"virology (West Nile virus, mice)","not_counts",0,0,"no named test on counts in the text; survival by log-rank")
# ---- 467
P(467,"oncology (colorectal cancer)","counts",46,46,"Tables 1-2 chi-square by EGFR expression and by KRAS status, metachronous and synchronous cohorts; zero columns (0/0) dropped; Table 2 header gives EGFR negative N = 17 but the cells sum to 10; some columns do not sum to N (recorded as printed)")
q="The correlation between clinicopathological features and EGFR expression or KRAS mutation was compared using a Chi-square test (for categorical variables) and Student t-test (for continuous variables)."
def T467(tab,coh,items):
    for nm,E,pe,K,pk in items:
        for lab,c,p in [("EGFR positive vs negative",E,pe),("KRAS wild type vs mutant",K,pk)]:
            # c given as list of levels: [(a,b),...] -> rows groups
            cols=[x for x in c if not (x[0]==0 and x[1]==0)]
            cc=[[x[0] for x in cols],[x[1] for x in cols]]
            R(467,"contingency_2xk",f"Chi-square test, {nm}, {lab}, {coh} cohort (2x{len(cols)})",cc,p,"asymptotic",f"table {tab}, exact",notes=f"rows: {lab.replace(' vs ',' / ')}; columns: levels"+("; zero column dropped" if len(cols)<len(c) else ""),quote=q,qloc="methods")
T467(1,"metachronous",[
 ("gender male / female",[(37,8),(30,9)],"0.547",[(36,18),(18,26)],"0.011"),
 ("tumor size >=5 / <5 cm",[(18,9),(49,8)],"0.04",[(19,15),(35,29)],"0.910"),
 ("tumor location colon / rectum",[(45,10),(22,7)],"0.518",[(30,31),(24,13)],"0.130"),
 ("histology well / moderately / poorly",[(1,1),(62,12),(4,4)],"0.044",[(1,1),(45,39),(8,4)],"0.688"),
 ("histology well+moderately / poorly",[(63,13),(4,4)],"0.028",[(46,40),(8,4)],"0.390"),
 ("AJCC stage I / II / III",[(6,2),(19,5),(42,10)],"0.928",[(5,4),(14,11),(35,29)],"0.993"),
 ("tumor depth T1-T4",[(0,0),(8,2),(48,14),(11,1)],"0.531",[(1,0),(4,6),(39,34),(10,4)],"0.344"),
 ("lymph node metastases N0 / N1 / N2",[(25,7),(30,6),(12,4)],"0.755",[(19,15),(21,22),(14,7)],"0.401"),
 ("vascular invasion yes / no",[(23,5),(44,12)],"0.701",[(25,12),(29,32)],"0.053"),
 ("perineurial invasion yes / no",[(23,4),(44,13)],"0.395",[(21,15),(33,29)],"0.624"),
 ("pre-op serum CEA >=5 / <5 ng/ml",[(27,7),(40,10)],"0.598",[(24,21),(30,23)],"0.482"),
 ("post-op serum CEA >=5 / <5 ng/ml",[(21,4),(46,13)],"0.356",[(20,10),(34,34)],"0.097")])
T467(2,"synchronous",[
 ("gender male / female",[(47,6),(26,4)],"0.787",[(35,31),(28,13)],"0.119"),
 ("tumor size >=5 / <5 cm",[(39,2),(34,8)],"0.047",[(28,26),(35,18)],"0.134"),
 ("tumor location colon / rectum",[(62,6),(11,4)],"0.055",[(46,38),(17,6)],"0.098"),
 ("histology well / moderately / poorly",[(2,0),(58,8),(13,2)],"0.862",[(2,1),(49,36),(12,7)],"0.873"),
 ("histology well+moderately / poorly",[(60,8),(13,2)],"0.866",[(51,37),(12,7)],"0.676"),
 ("tumor depth T1-T4",[(1,0),(3,1),(48,7),(21,2)],"0.792",[(1,0),(3,3),(45,29),(14,12)],"0.734"),
 ("lymph node metastases N0 / N1 / N2",[(17,4),(28,2),(28,4)],"0.407",[(14,10),(25,15),(24,19)],"0.824"),
 ("vascular invasion yes / no",[(33,4),(40,6)],"0.756",[(29,21),(34,23)],"0.863"),
 ("perineurial invasion yes / no",[(36,5),(37,5)],"0.968",[(32,25),(31,19)],"0.539"),
 ("pre-op serum CEA >=5 / <5 ng/ml",[(58,7),(15,3)],"0.496",[(49,35),(14,9)],"0.827"),
 ("post-op serum CEA >=5 / <5 ng/ml",[(21,4),(46,6)],"0.568",[(43,29),(20,15)],"0.799")])
# ---- 468
P(468,"parasitology (epidemiology)","counts",3,3,"Table 3 chi-squared tests of positivity by ethnicity, sex, environment (no test for age groups)")
q="Lastly, p-values and Chi-squared values calculated from the Chi-squared test of independence were used to assess the statistical significance of these associations, allowing us to reject the hypothesis that observed differences occurred by random chance."
for nm,a,n1,b,n2,st,p in [("ethnicity Roma / non-Roma",135,848,14,1655,"227.56","< 0.01**"),("sex men / women",80,1318,69,1185,"0.068","0.7"),("environment rural / urban",93,1286,56,1217,"7.73","< 0.01**")]:
    R(468,"contingency_2xk",f"Chi-squared test of independence, stool sample positive for intestinal parasites by {nm} (2x2)",[[a,n1-a],[b,n2-b]],p,"asymptotic","table 3, derived: negative = samples minus positive",stat="χ2 = "+st,notes=f"rows: {nm.split(' ',1)[1]}; columns: positive / negative",quote=q,qloc="methods")
P(469,"biomedical research (cardiomyocytes, in vitro)","not_counts",0,0,"Wilcoxon on contractility measurements (paired, continuous)")
# ---- 470
P(470,"entomology (insecticide resistance)","counts",12,6,"kdr genotype vs phenotype chi-square (epiR odds ratio analysis), text and Table 2; 6 synergist chi-square tests give only % mortality (replicates of 25; counts not printed); Table 1 chi-square is probit goodness of fit (not in scope)")
qm="The correlation between resistance phenotype and the kdr genotype was investigated by calculating the odds ratio, using the epiR package in R version 4.1.1 ( https://cran.r-project.org/bin/windows/base/ , accessed on 5 December 2021)."
for ins,nm,c,st,p,qq in [("λ-cyhalothrin","CC vs FF",[[3,29],[6,23]],"x2 = 0.78","0.37","for CC vs. FF (x 2 = 0.78, p = 0.37)"),
  ("λ-cyhalothrin","FC vs FF",[[10,29],[13,23]],"x2 = 0.97","0.33","for FC vs. FF (x 2 = 0.97 ( p = 0.33)"),
  ("λ-cyhalothrin","CC + FC vs FF",[[13,29],[19,23]],"x2 = 1.82","0.18","for CC + CF vs. FF (x 2 = 1.82, p = 0.18)"),
  ("DDT","CC vs FF",[[0,22],[10,27]],"x2 = 3.48","0.06","x 2 = 3.48, p = 0.06"),
  ("DDT","CC + FC vs FF",[[12,22],[10,27]],"x2 = 0.57","0.45","x 2 = 0.57, p = 0.45"),
  ("DDT","FC vs FF",[[12,22],[0,27]],"x2 = 9.33","0.02","x 2 = 9.33, p = 0.02")]:
    R(470,"contingency_2xk",f"chi-square (epiR 2x2 analysis), F1534C genotype {nm}, {ins} alive vs dead females (2x2)",c,p,"asymptotic","table 2 and text, exact (combined genotypes summed)",stat=st,notes=f"rows: alive / dead; columns: {nm.split(' vs ')[0]} / FF",quote=qm+"|"+qq,qloc="methods|results text",sw="epiR (R 4.1.1)")
# ---- 471
P(471,"immunology (vaccines)","counts",2,2,"Table 1 Fisher's test, Janssen vs Pfizer boosters")
q="Comparison between groups were performed using the Fisher’s test for categorical variables and the Mann Whitney U T test for age."
R(471,"contingency_2xk","Fisher's test, sex male / female, Janssen vs Pfizer booster (2x2)",[[16,8],[16,8]],">0.99","exact","table 1, exact",notes="rows: Janssen (24) / Pfizer (24); columns: males / females",quote=q,qloc="table footnote")
R(471,"contingency_2xk","Fisher's test, prior vaccination platform viral vector / mRNA, Janssen vs Pfizer booster (2x2)",[[17,7],[12,12]],"0.24","exact","table 1, exact",notes="rows: Janssen (24) / Pfizer (24); columns: viral vector / mRNA",quote=q,qloc="table footnote")
P(472,"neuroscience (mouse genetics)","not_counts",0,0,"Wilcoxon in Seurat for differential expression; no test on counts")
P(473,"parasitology (wildlife)","no_counts",7,0,"seasonal effect on detection by chi-square (Fisher when < 5) for 7 parasite categories; counts per season not printed (only cestodes p = 0.04 and pairwise p); one sizes row (4 seasons x detected / not, n = 911 fecal samples)")
SZ(473,"contingency_2xk","Chi-square test (Fisher exact test when fewer than five occurrences), detection by season, per parasite category",4,2,911,"unspecified",quote="Concerning a potential seasonal effect on parasite detection, data were processed using a Chi-square test for each category of parasites: all parasites, nematodes, and cestodes, going as far as the genus level for Taenia and species level for the most represented species (i.e.; Uncinaria stenocephala , Taenia hydatigena and E. granulosus s.s ).",qloc="methods",ntests=7,notes="cestodes p = 0.04; seasons grouped to 2 when < 5 occurrences")
P(474,"medicine (congress abstracts, French Guiana)","not_counts",0,0,"collection of congress abstracts in French; p-values for proportions without a named test (e.g. 18/12 574 vs 6/688, p = 0,001 with OR); Mann-Whitney only on continuous variables")
P(475,"oncology (circulating tumor cells, mouse models)","no_counts",1,0,"power statement for a one-sided chi-square test (approximation for Fisher) with 20 mice per group, 94% power; effect sizes not stated, so no power row; tests used are ANOVA, log-rank, Cox")
# ---- 476
P(476,"medicine (gynecology, microbiome)","counts",15,15,"Tables 1-2 Fisher's exact test, non-obese (67) vs obese (42); zero columns (0/0) dropped; Table 2 obesity p = 0.002 while abstract and Fig. 2 give p < 0.001; Table 3 over time points uses McNemar on repeated samples (not in scope)")
q1="a Calculated using Fisher’s exact test."
q2="Fisher’s exact test employed as small numbers were present for each group (e.g. diabetic)"
qm="Differences in categorical clinical parameters between the two main groups of interest (non-obese versus obese) were assessed using Fisher’s exact test for each of the listed characteristics"
def r476(tab,nm,c,p,q,ql,grp="non-obese vs obese"):
    cols=[i for i in range(len(c[0])) if c[0][i]+c[1][i]>0]
    cc=[[r[i] for i in cols] for r in c]
    R(476,"contingency_2xk",f"Fisher's exact test, {nm}, {grp} (2x{len(cols)})",cc,p,"exact",f"table {tab}, exact",notes=f"rows: {grp.replace(' vs ',' / ')}; columns: levels"+("; zero columns dropped" if len(cols)<len(c[0]) else ""),quote=q,qloc=ql)
for nm,c,p in [("ethnicity (Caucasian, Asian, Black, other)",[[48,3,12,4],[22,5,15,0]],"0.024"),("parity nulliparous / parous",[[44,23],[7,35]],"<0.001"),("smoking current / non-smoker",[[11,56],[2,40]],"0.128"),
 ("HVS result normal / abnormal / unknown",[[46,15,6],[36,6,0]],"0.062"),("abnormal HVS result (BV, E. coli, S. aureus, GBS, yeast, mixed coliforms, unknown), women with abnormal HVS",[[3,1,1,2,0,0,8],[1,0,0,3,1,1,0]],"0.076"),
 ("menopause status pre / post",[[50,17],[26,16]],"0.233"),("phase of menstrual cycle (luteal, follicular, ovulation, unknown), premenopausal",[[24,15,0,11],[7,8,1,10]],"0.115"),
 ("use of contraception (nil, condoms, COCP, POP, copper IUD, Mirena, ring, implant, injection), premenopausal",[[27,5,12,1,0,3,0,2,0],[20,0,1,0,0,5,0,0,0]],"0.016"),
 ("use of HRT yes / no, postmenopausal",[[5,12],[1,15]],"0.175"),("diabetes status non-diabetic / diabetic",[[65,2],[32,10]],"0.001"),
 ("diabetic treatment (diet, metformin, metformin + 2nd, other oral, insulin), diabetic women",[[1,0,0,1,0],[3,3,0,0,4]],"0.212"),("HOMA-IR insulin resistant / not / unknown",[[2,5,60],[5,5,32]],"0.136")]:
    r476(1,nm,c,p,qm+"|"+q1,"methods|table footnote")
r476(2,"vaginal microbiota genus group (Lactobacillus dominant, Gardnerella dominant, high diversity) by obesity",[[41,16,10],[12,12,18]],"0.002",qm.split(" for each")[0]+"|"+q2,"methods|table footnote")
r476(2,"vaginal microbiota genus group by diabetes status",[[49,25,23],[4,3,5]],"0.451",q2,"table footnote",grp="non-diabetic vs diabetic")
r476(2,"vaginal microbiota genus group by insulin resistance status",[[4,2,4],[2,2,3]],"1.000",q2,"table footnote",grp="non-insulin resistant vs insulin resistant")
P(477,"psycholinguistics (vowel perception)","no_counts",1,0,"Pearson chi-square, direction (10) x answer (3), χ2(18) = 998.986; Table 3 gives only percentages; number of responses not stated (timeouts excluded), no sizes row")
P(478,"oncology (cervical cancer, transcriptomics)","not_counts",0,0,"Mann-Whitney on expression (continuous)")
# ---- 479
P(479,"ophthalmology","counts",4,2,"Table 1 gender and occlusion site over 3 groups with P but no categorical test named (methods name t-test, Mann-Whitney, ANOVA); recorded as 'test not named' (as part d); final VA and edema proportions (no significant differences) only as % in figures")
for nm,c,p in [("gender male / female",[[28,8,10],[18,10,7]],"0.482"),("site of venous occlusion superior / inferior",[[34,13,10],[12,5,7]],"0.489")]:
    R(479,"contingency_2xk",f"test not named, {nm}, major BRVO vs macular BRVO vs hemispheric RVO (2x3)",c,p,"unspecified","table 1, exact",notes="rows: levels; columns: major BRVO (46), macular BRVO (18), HSRVO (17); no categorical test named in the paper",quote="none",qloc="")
# ---- 480
P(480,"medicine (gastroenterology, IBD)","counts",9,8,"Table 1 chi-square, statin exposed (57) vs non-exposed (585); disease extent levels sum to 46 and 522 (missing data); NSAID 8.8% vs 8.2% printed p = 0.11; propensity-matched ACRN (7% vs 9.6%, p = 0.57) in supplement only")
q="Categorical variables were reported as count and percentages and compared using the chi-square test.|Differences between categorical variables were tested with the two-sided chi-square test."
for nm,c,p,src in [("male sex",[[31,26],[296,289]],"0.59","table 1, derived: female = n minus male"),
  ("IBD diagnosis UC / CD / indeterminate",[[43,11,3],[272,292,21]],"<0.0001","table 1, exact"),
  ("primary sclerosing cholangitis",[[4,53],[118,467]],"0.02","table 1, derived: no = n minus yes"),
  ("disease extent limited / intermediate / extensive",[[4,15,27],[54,157,311]],"0.15","table 1, exact"),
  ("biologics use",[[10,47],[274,311]],"<0.0001","table 1, derived: no = n minus yes"),
  ("thiopurine use",[[19,38],[343,242]],"<0.0001","table 1, derived: no = n minus yes"),
  ("5-ASA use",[[49,8],[489,96]],"0.64","table 1, derived: no = n minus yes"),
  ("NSAID use",[[5,52],[48,537]],"0.11","table 1, derived: no = n minus yes")]:
    R(480,"contingency_2xk",f"two-sided chi-square test, {nm}, statin exposed vs non-exposed (2x{len(c[0])})",c,p,"asymptotic",src,notes="rows: statin exposed (57) / non-exposed (585); columns: levels or yes / no",quote=q,qloc="methods|table footnote")
P(481,"neurology (neuroimaging)","counts_no_result",1,0,"chi-square named (proportions); sex by group (HC, PD, PSP) printed in Table 1 but no test result printed; Hoehn-Yahr (ordinal) compared by Kruskal-Wallis without per-level counts")
# ---- 482
P(482,"medicine (cardiology, emergency medical services)","counts",12,12,"Table 2 chi-square, pre-pandemic 2019 (231) vs pandemic 2020 (278)")
q="We used the chi-square test for categorical variables and independent sample Student's t -test or Mann-Whitney U test for continuous variables as appropriate."
for nm,c,p,src in [("age categories <35 / 35-64 / 65-84 / >=85",[[9,76,108,38],[15,122,99,42]],"0.04","exact"),("male sex",[[137,94],[174,104]],"0.49","derived: no = n minus yes"),
 ("arrest location home / nursing home / public",[[145,43,41],[210,31,37]],"0.009","exact"),("witnessed arrest",[[122,109],[140,138]],"0.58","derived: no = n minus yes"),
 ("shockable rhythm (VF/VT)",[[64,167],[64,214]],"0.24","derived: no = n minus yes"),("bystander CPR",[[142,89],[141,137]],"0.02","derived: no = n minus yes"),
 ("bystander use of AED",[[12,219],[4,274]],"0.02","derived: no = n minus yes"),("total response time >=6 vs <6 min",[[132,99],[196,82]],"0.002","derived: <6 = n minus >=6"),
 ("total response time categories <4 / 4-5 / 5-6 / 6-7 / 7-8 / >=8 min",[[15,36,48,52,33,47],[13,26,43,57,44,95]],"0.01","exact"),
 ("return of spontaneous circulation",[[95,136],[95,183]],"0.11","derived: no = n minus yes"),("admitted alive to hospital",[[74,157],[65,213]],"0.03","derived: no = n minus yes"),
 ("survival to hospital discharge",[[34,197],[22,256]],"0.02","derived: no = n minus yes")]:
    R(482,"contingency_2xk",f"chi-square test, {nm}, 2019 vs 2020 (2x{len(c[0])})",c,p,"asymptotic","table 2, "+src,notes="rows: pre-pandemic 2019 (231) / pandemic 2020 (278); columns: levels or yes / no; some variables have missing data (footnote dagger), denominators taken as group n",quote=q,qloc="methods",sw="SAS 9.4")
# ---- 483
P(483,"immunology (vaccines)","counts",22,22,"Table 1 chi-square, 4 doses (40) vs 5 doses (16); side effect types among participants with side effects (16 and 3)")
q="Chi-square was applied to test for differences of categorical data."
for nm,a,n1,b,n2,p in [("female sex",27,40,6,16,"0.0393*"),("hypertension",4,40,1,16,"0.6566"),("allergy or asthma",4,40,1,16,"0.6566"),("dyslipidemia",3,40,1,16,"0.8697"),("diabetes mellitus",3,40,0,16,"0.2602"),
  ("hyperthyroid",2,40,2,16,"0.3249"),("chronic hepatitis B",1,40,0,16,"0.5234"),("breast cancer",1,40,0,16,"0.5234"),("syringomyelia",1,40,0,16,"0.5234"),("systemic lupus erythematous",1,40,0,16,"0.5234"),
  ("vaccination program CV+CV+DNA+DNA",4,40,2,16,"0.7847"),("vaccination program CV+CV+DNA+mRNA",19,40,8,16,"0.8657"),("vaccination program CV+CV+mRNA+mRNA",17,40,6,16,"0.7312"),
  ("side effects after vaccination",16,40,3,16,"0.1644"),("fatigue (among those with side effects)",9,16,1,3,"0.4657"),("headache (among those with side effects)",8,16,1,3,"0.5957"),("fever (among those with side effects)",5,16,2,3,"0.2432"),
  ("muscle pain (among those with side effects)",2,16,1,3,"0.3638"),("numbness (among those with side effects)",1,16,0,3,"0.6564"),("skin rash (among those with side effects)",1,16,0,3,"0.6564"),("COVID-19 after the final dose",7,40,2,16,"0.6453")]:
    R(483,"contingency_2xk",f"chi-square, {nm}, 4 doses vs 5 doses (2x2)",[[a,n1-a],[b,n2-b]],p,"asymptotic","table 1, derived: no = n minus yes",notes=f"rows: 4 doses (n={n1}) / 5 doses (n={n2}); columns: yes / no",quote=q,qloc="methods",sw="GraphPad Prism 9.5.1")
# ---- 484
P(484,"oncology (colorectal cancer, lncRNA)","counts",8,8,"Table 1 AGAP2-AS1 low vs high by clinicopathologic features (x2 test named in methods); age row prints P = 1.681 (not a probability) and its high column sums to 59, other rows to 58")
q="Data was analyzed by Student's t test, Mann-Whitney U test and x2 test."
for nm,c,p,nt in [("age <60 / >=60",[[33,25],[31,28]],"1.681","; printed P = 1.681 is not a valid p-value; high column sums to 59"),("gender male / female",[[32,26],[35,23]],"0.472",""),("tumor size <5 / >=5 cm",[[43,15],[42,16]],"0.615",""),
 ("location colon / rectum",[[31,27],[32,26]],"0.850",""),("differentiation well-moderate / poor",[[49,9],[46,12]],"0.313",""),("tumor stage I-II / III-IV",[[34,24],[17,39]],"0.016",""),
 ("depth of tumor T1-T2 / T3-T4",[[15,43],[10,48]],"0.087",""),("distant metastasis absent / present",[[48,10],[49,9]],"0.634","")]:
    R(484,"contingency_2xk",f"x2 test, {nm}, AGAP2-AS1 low vs high expression (2x2)",c,p,"asymptotic","table 1, exact",notes="rows: low / high AGAP2-AS1; columns: levels"+nt,quote=q,qloc="methods",rem="true" if p=="1.681" else "",ren="printed P = 1.681 is above 1" if p=="1.681" else "")
P(485,"pharmacology (obstetrics, PK modeling)","not_counts",0,0,"population PK modeling; no test on counts")
# ---- 486
P(486,"oncology (lung cancer, NK cells)","counts",9,9,"Tables 1-4 chi-square on NK infiltration grade (1-3); Table 1 compares three markers on the same 84 patients (not independent samples)")
q="If the data is enumeration data, Chi-square test was used."
for tab,nm,c,st,p,nt in [(1,"NK infiltration grade 1-3 by marker CD56 / CD16 / CD56CD16",[[37,19,28],[38,19,27],[38,20,26]],"0.126","0.998","; rows: markers measured on the same 84 patients (not independent)"),
 (2,"CD56+CD16+ NK infiltration grade 1-3 by pathological type (squamous, adenocarcinoma, large cell)",[[9,12,16],[23,6,8],[5,1,4]],"11.800","0.019 *",""),
 (3,"CD56+CD16+ NK infiltration grade 1-3 by sex male / female",[[29,16,19],[8,3,9]],"1.843","0.398",""),
 (3,"CD56+CD16+ NK infiltration grade 1-3 by age <=60 / >60",[[18,7,14],[19,12,14]],"0.919","0.632",""),
 (3,"CD56+CD16+ NK infiltration grade 1-3 by smoking history no / yes",[[13,1,13],[24,18,15]],"9.066","0.011*",""),
 (3,"CD56+CD16+ NK infiltration grade 1-3 by primary tumor T1-T2 / T3-T4",[[23,7,8],[14,12,20]],"7.958","0.019*",""),
 (3,"CD56+CD16+ NK infiltration grade 1-3 by regional lymph node N0-N1 / N2-N3",[[4,7,6],[33,12,22]],"5.307","0.070",""),
 (3,"CD56+CD16+ NK infiltration grade 1-3 by metastasis M0 / M1",[[34,18,23],[3,1,5]],"2.346","0.309",""),
 (4,"survival time <12 / 13-24 / >25 months by NK infiltration level 1-3",[[10,21,6],[4,9,6],[2,14,12]],"7.017","0.030 *","")]:
    R(486,"contingency_2xk" if len(c)==2 else "contingency_rxc",f"Chi-square test, {nm}",c,p,"asymptotic",f"table {tab}, exact",stat="χ2 = "+st,notes="rows: groups; columns: categories"+nt,quote=q,qloc="methods",sw="SPSS 17.0")
P(487,"neuroscience (mice)","not_counts",0,0,"Kruskal-Wallis on continuous measures")
P(488,"microbiology (diagnostics)","not_counts",0,0,"Kruskal-Wallis / Mann-Whitney on continuous measures")
# ---- 489
P(489,"medicine (reproductive medicine, IVF)","counts",5,5,"tables are images (read from the Europe PMC supplementary files zip, src/img/PMC6799863/); Table 1 (pregnant vs not) and Table 2 (4 AFC quartile groups), Pearson's chi-squared test (footnote dagger)")
q="Student t test was performed for evaluating the statistical relations between the subgroups, and the Chi-squared test was used to evaluate the significance of the proportion of the categorical variables."
q2="When the patients were divided into 4 groups according to AFC quartiles, 1-way analysis of variance and Chi-squared test were used to ascertain the significant differences among these groups."
for tab,nm,c,p,qq in [(1,"type of infertility primary / secondary, pregnancy vs no pregnancy",[[1537,1389],[2705,2638]],".103",q),
 (1,"insemination method IVF / ICSI / IVF+ICSI, pregnancy vs no pregnancy",[[2375,470,81],[4308,921,114]],".089",q),
 (1,"female cause of infertility PCOS / tubal / uterine / other, pregnancy vs no pregnancy",[[616,1957,186,167],[1304,3455,333,251]],".002",q),
 (2,"female cause of infertility PCOS / tubal / uterine / other by AFC quartile group (1-8, 9-12, 13-17, >=18)",[[737,993,123,69],[233,1723,165,140],[212,1593,148,112],[738,1103,83,97]],"<.001",q2),
 (2,"clinical pregnancy yes / no by AFC quartile group (1-8, 9-12, 13-17, >=18)",[[543,1922-543],[800,2261-800],[772,2065-772],[811,2021-811]],"<.001",q2)]:
    R(489,"contingency_2xk" if len(c)==2 else "contingency_rxc",f"Pearson's Chi-squared test, {nm}",c,p,"asymptotic",f"table {tab} (image), exact" if "clinical" not in nm else f"table {tab} (image), derived: no = group N minus pregnancies",notes="counts read from the table image; rows: groups; columns: levels",quote=qq,qloc="methods")
# ---- 490
P(490,"otolaryngology (pediatrics, virology)","counts",2,2,"EBV positivity by sex (chi-square, text) and by age group (Table 1, test not named, p = 0.051)")
R(490,"contingency_2xk","chi-square test, EBV DNA positive / negative, male vs female (2x2)",[[20,16],[9,5]],"0.574","asymptotic","table 1, exact",notes="rows: male (36) / female (14); columns: EBV positive / negative",quote="There were no significant differences in the prevalence of EBV DNA in tonsils between the two sex groups ( P = 0.574, chi‐square test).",qloc="results text")
R(490,"contingency_2xk","test not named (chi-square named for sex in the same paragraph), EBV DNA positive / negative by age group <=5 / 6-10 / 11-15 years (2x3)",[[2,21,6],[7,10,4]],"0.051","unspecified","table 1, exact",notes="rows: EBV positive / negative; columns: age groups",quote="Statistical analyses have shown a borderline significant association between EBV DNA detection and age ( P = 0.051).",qloc="results text")
# ---- 491
P(491,"orthopedics (shoulder)","counts",10,10,"Tables 1 and 3 chi-square (Y); Table 3 has two count typos recorded as printed: sex FT-surgery male 56 (56.8%) where 50 fits 56.8% of 88, physician 2 FT-no-surgery 87 (10.1%) where 7 fits; Table 1 race no-tear column sums to 117")
qy="Y statistics performed via the chi-square test"
qm="Statistical differences in demographic and clinical characteristics were analyzed with the Independent T-test and ANOVA for continuous parametric data (age, BMI) and chi-square test for categorical variables"
for tab,grp,nm,c,p,nt in [(1,"no tear vs partial tear vs FT tear","race (white, black, Hispanic, Asian, other)",[[75,66,89],[21,13,37],[11,5,19],[5,2,4],[5,4,8]],"0.362Y","; no-tear column sums to 117 (n = 118)"),
 (1,"no tear vs partial tear vs FT tear","sex male / female",[[56,45,90],[62,45,67]],"0.236Y",""),
 (1,"no tear vs partial tear vs FT tear","ordering physician 1-4",[[51,30,39],[11,10,15],[8,6,13],[48,44,90]],"0.083Y",""),
 (1,"no tear vs partial tear vs FT tear","insurance (private, Medicare, Medicaid, other)",[[51,27,51],[25,17,33],[38,39,66],[4,7,7]],"0.226Y",""),
 (1,"no tear vs partial tear vs FT tear","previous shoulder PT and/or CSI yes / no",[[57,52,70],[61,38,87]],"0.134Y",""),
 (3,"FT surgery vs FT no surgery","race (white, black, Hispanic, Asian, other)",[[48,41],[19,18],[13,6],[2,2],[6,2]],"0.575Y",""),
 (3,"FT surgery vs FT no surgery","sex male / female",[[56,40],[38,29]],"0.885Y","; printed male 56 (56.8%) for FT-surgery: 56.8% of 88 is 50, and 50 + 38 = 88; recorded as printed"),
 (3,"FT surgery vs FT no surgery","ordering physician 1-4",[[17,22],[8,87],[8,5],[55,35]],"0.308Y","; printed 87 (10.1%) for physician 2, FT-no-surgery: 10.1% of 69 is 7; recorded as printed"),
 (3,"FT surgery vs FT no surgery","insurance (private, Medicare, Medicaid, other)",[[29,22],[15,18],[39,27],[5,2]],"0.487Y",""),
 (3,"FT surgery vs FT no surgery","previous shoulder PT and/or CSI yes / no",[[35,35],[53,34]],"0.171Y","")]:
    R(491,"contingency_2xk" if len(c)==2 else "contingency_rxc",f"chi-square test, {nm}, {grp}",c,p,"asymptotic",f"table {tab}, exact",notes=f"rows: levels; columns: {grp}"+nt,quote=qm+"|"+qy,qloc="methods|table header",rem="true" if "printed" in nt and tab==3 else "",ren=("typo in the printed count: "+nt.split("; ",1)[1]) if "printed" in nt and tab==3 else "")
P(492,"immunology (hereditary hemorrhagic telangiectasia)","counts",1,1,"Table 1 sex HHT vs controls with p > 0.999 but no categorical test named (methods: Mann-Whitney / Kruskal-Wallis); recorded as 'test not named'")
R(492,"contingency_2xk","test not named, sex male / female, HHT vs controls (2x2)",[[20,20],[10,10]],"p > 0.999","unspecified","table 1, derived: female = n minus males",notes="rows: HHT (40) / controls (20); columns: males / females",quote="none",qloc="")
P(493,"biomedical research (muscle biology)","not_counts",0,0,"Wilcoxon on protein quantification (continuous)")
P(494,"oncology (epidemiology, cholangiocarcinoma)","no_counts",2,0,"chi-squared tests of homogeneity of stage distribution and of resection proportions across periods; counts only in supplementary tables (S3, S4); main text gives percentages and 'statistically significant' without p; no sizes rows (levels and n per test not stated)")
P(495,"biomedical research (pharmacology, cells)","not_counts",0,0,"Wilcoxon / Mann-Whitney on continuous measures")
P(496,"entomology (toxicology)","not_counts",0,0,"chi-square only as probit goodness of fit (PoloPlus); bootstrap tests on life-table parameters")
# ---- 497
P(497,"dentistry (periodontology, obstetrics)","counts",18,18,"Tables 1-2 chi-square, premature birth cases (185) vs controls (370); history of trauma cases sum to 189 (as printed)")
q="Descriptive statistics, including chi-square analysis was conducted as part of the background to the main hypothesis testing analysis that used multiple logistic regression."
for tab,nm,c,st,p in [(1,"age category 16-25 / 26-35",[[68,117],[149,221]],"0.639","0.24"),(1,"education level (none, primary, secondary, tertiary)",[[14,96,68,7],[23,168,147,32]],"5.864","0.118"),
 (1,"employment status (farmer, employed, student, not employed)",[[130,15,9,31],[221,56,23,70]],"7.635","0.054"),(1,"residence rural / urban",[[175,10],[338,32]],"1.855","0.115"),
 (1,"social economic category 1 / 2 / 3",[[18,67,100],[38,124,208]],"0.4","0.819"),
 (2,"periodontitis healthy / periodontitis",[[31,154],[229,141]],"100.9","< 0.001"),(2,"ever used tobacco yes / no",[[5,180],[2,368]],"4.63","0.031"),
 (2,"mothers' weight 30-50 / 51-75 / >=76 kg",[[37,143,5],[20,332,18]],"29.19","< 0.001"),(2,"history of malaria yes / no",[[56,129],[78,292]],"5.69","0.017"),
 (2,"history of urinary tract infection yes / no",[[28,157],[32,338]],"5.38","0.02"),(2,"history of respiratory tract infection yes / no",[[6,179],[5,365]],"2.27","0.132"),
 (2,"other illness during pregnancy yes / no",[[5,180],[6,364]],"0.74","0.39"),(2,"history of premature delivery yes / no",[[28,157],[3,367]],"47.98","< 0.001"),
 (2,"history of stress yes / no",[[55,130],[57,313]],"15.71","< 0.001"),(2,"history of trauma yes / no",[[10,179],[12,358]],"1.514","0.218"),
 (2,"violence during pregnancy yes / no",[[31,154],[19,351]],"20.321","< 0.001"),(2,"other causes of stress yes / no",[[30,155],[36,334]],"4.952","0.026"),
 (2,"inter-conception period 12-24 / >24 months",[[55,130],[52,318]],"19.474","< 0.001")]:
    R(497,"contingency_2xk",f"chi-square, {nm}, cases vs controls (2x{len(c[0])})",c,p,"asymptotic",f"table {tab}, exact",stat="χ2 = "+st,notes="rows: cases / controls; columns: levels"+("; cases sum to 189" if "trauma" in nm else ""),quote=q,qloc="methods")
P(498,"psychology (decision making)","not_counts",0,0,"regression models; no test on counts")
# ---- 499
P(499,"neurology (dementia, neuroimaging)","counts",3,3,"diagnosis x APOE e4 (Fisher, text), CDR (Fisher, Table 2 and text), sex (chi-square or Fisher, Table 2); text gives MCI carriers 19, but MCI n = 79 and carriers n = 49 imply 17; recorded as printed")
qm="Among the two groups, including carriers and non-carriers, demographic variables were compared using two-tailed Student's t -test for continuous variables, the chi-square independent test for categorical variables, and Fisher's exact test as appropriate."
R(499,"contingency_2xk","Fisher's exact test, diagnosis AD / MCI / normal, APOE e4 carriers vs non-carriers (2x3)",[[19,19,13],[19,62,36]],"0.008","exact","text (results), exact",notes="rows: carriers / non-carriers; columns: AD, MCI, normal; printed carrier counts sum to 51, not 49 (MCI carriers 19 vs 79 - 62 = 17)",quote="Fisher's exact test revealed an association between participants' diagnoses and the APOE e4 allele (Fisher's exact test p -value = 0.008).",qloc="results text",sw="STATA 16",rem="true",ren="carriers per diagnosis sum to 51 but 49 carriers; MCI 19 + 62 = 81 but MCI n = 79")
R(499,"contingency_2xk","Fisher's exact test, global CDR 0 / 0.5 / 1 / 2, APOE e4 carriers vs non-carriers (2x4)",[[13,17,13,6],[36,62,16,3]],"0.009","exact","table 2, exact",notes="rows: carriers (49) / non-carriers (117); columns: CDR 0, 0.5, 1, 2",quote="Regarding global CDR scores, the numbers of APOE e4 carriers and non-carriers differed significantly (Fisher's exact test p -value = 0.009).",qloc="results text",sw="STATA 16")
R(499,"contingency_2xk","chi-square or Fisher's exact test as appropriate (not stated per row), female sex, APOE e4 carriers vs non-carriers (2x2)",[[31,18],[70,47]],"0.679","unspecified","table 2, derived: male = n minus female",notes="rows: carriers (49) / non-carriers (117); columns: female / male",quote=qm,qloc="methods",sw="STATA 16")
P(500,"otolaryngology (laryngopharyngeal reflux)","not_counts",0,0,"Wilcoxon / Kruskal-Wallis / Mann-Whitney on scores and measurements (sums of scores treated as continuous; no per-level counts)")
P(501,"education (neural network evaluation)","not_counts",0,0,"no statistical test on counts")
P(502,"plant biology (heavy metal tolerance)","not_counts",0,0,"exact Kruskal-Wallis / Mann-Whitney on T50 and concentrations (continuous)")
P(503,"sports medicine (meta-analysis)","not_research",0,0,"meta-analysis of RCTs; chi-square only for heterogeneity and pooled RR")
# ---- 504
P(504,"demography (aging, survey)","no_counts",34,0,"Table 2 Pearson chi-square of living alone by 11 factors, for men, women and all; only % living alone of large groups printed, and several % fit no integer count (e.g. 6.2% of 524), so no rebuild; 9 sizes rows grouped by stratum and number of levels")
q="We used the Pearson chi-square tests to identify initial bivariate associations and multivariable complementary log-log regression to estimate factors associated with living alone."
for strat,n,groups in [("all",2382,[(2,6,"gender, residence, poverty, ill or injured, disabled, NCD"),(3,4,"marital status, education, relationship to head, source of earnings"),(4,2,"age group, region")]),
                       ("men",1136,[(2,5,"residence, poverty, ill or injured, disabled, NCD"),(3,4,"marital status, education, relationship to head, source of earnings"),(4,2,"age group, region")]),
                       ("women",1246,[(2,5,"residence, poverty, ill or injured, disabled, NCD"),(3,4,"marital status, education, relationship to head, source of earnings"),(4,2,"age group, region")])]:
    for k,nt,vars_ in groups:
        SZ(504,"contingency_2xk",f"Pearson chi-square test, living alone yes / no by {vars_} ({strat})",k,2,n,"asymptotic",quote=q,qloc="methods",ntests=nt,notes=f"stratum: {strat}; only % living alone printed")
# ---- 505
P(505,"medicine (cardiology, CT imaging)","counts",12,12,"Table 1 patients group A (88) vs B (139); Table 2 vessels FFR < 0.8 (91) vs >= 0.8 (155) (vessels clustered within patients); chi-square named in methods")
q="Independent-sample t -test, Mann-Whitney U -test, and chi-square test were applied to compare the difference of EAT parameters, FAI lesion , FAI normal , plaque characteristics, and traditional CAD risk factors between patients (or vessels) with and without FFR abnormity."
for nm,a,b,p in [("male sex",64,89,"0.22"),("diabetes mellitus",24,37,"0.9"),("hypertension",53,82,"0.89"),("hypercholesterolemia",24,42,"0.72"),("smoking history",33,38,"0.18"),("family history",13,16,"0.67")]:
    R(505,"contingency_2xk",f"chi-square test, {nm}, group A vs group B (2x2)",[[a,88-a],[b,139-b]],p,"asymptotic","table 1, derived: no = group n minus yes",notes="rows: group A (88) / group B (139); columns: yes / no",quote=q,qloc="methods")
R(505,"contingency_2xk","chi-square test, ICA stenosis <50% / 50-70% / >70%, vessels FFR <0.8 vs >=0.8 (2x3)",[[0,39,52],[41,93,21]],"<0.01","asymptotic","table 2, exact",notes="rows: FFR <0.8 (91 vessels) / >=0.8 (155 vessels); columns: stenosis categories",quote=q,qloc="methods")
for nm,a,b,p in [("low-attenuation plaque",13,15,"0.27"),("napkin-ring sign",7,13,"0.85"),("spotty calcification",19,42,"0.26"),("positive remodeling",46,93,"0.15"),("lesion with high-risk plaque",24,29,"0.16")]:
    R(505,"contingency_2xk",f"chi-square test, {nm}, vessels FFR <0.8 vs >=0.8 (2x2)",[[a,91-a],[b,155-b]],p,"asymptotic","table 2, derived: no = vessels minus yes",notes="rows: FFR <0.8 (91) / >=0.8 (155); columns: yes / no; vessels, not patients",quote=q,qloc="methods")
