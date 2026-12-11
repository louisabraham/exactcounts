import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import *

AS = "Chi-square test or Fisher exact test as appropriate (not stated which)"

# ---------------------------------------------------------------- 56
paper(56, "medicine (pancreatic surgery, interventional radiology)", "counts",
      note="Tables 2-3, survival vs mortality; Table 4 p-values from logistic regression (not counted); bile leakage total 5 does not match 9 + 5")
ctx(software="R 4.3.2", test=AS, method="unspecified", stat="chisq",
    quote="Categorical variables were compared using the χ² test or Fisher’s exact test, as appropriate.", loc="methods",
    groups=("survival", "mortality"), n=(64, 24), src="table 2")
tab("gender male / female", [[38, 26], [18, 6]], "0.218")
yn("hypertension", 35, 8, "0.095")
yn("diabetes", 5, 6, "0.063")
tab("pathology diagnosis (6 levels)", [[16, 21, 4, 10, 7, 6], [7, 13, 1, 3, 0, 0]], "0.223")
yn("POPF", 38, 20, "0.044")
yn("gastrointestinal fistula", 4, 1, "1")
yn("bile leakage", 9, 5, "0.516", notes="total column prints 5 (5.7), not 14")
yn("intra-abdominal infection", 27, 16, "0.056")
yn("coagulopathy", 17, 14, "0.011")
tab("severity of PPH grade B / C", [[30, 34], [6, 18]], "0.088")
ctx(src="table 3")
for lab, a, b, p in [("bleeding site negative", 15, 3, "0.376"), ("bleeding site common hepatic artery", 13, 10, "0.057"),
                     ("bleeding site stump of GDA", 11, 5, "0.759"), ("bleeding site SMA", 7, 1, "0.438"),
                     ("bleeding site proper hepatic artery", 10, 3, "1"), ("bleeding site right hepatic artery", 2, 1, "1"),
                     ("bleeding site left hepatic artery", 3, 1, "1"), ("bleeding site left gastric artery", 5, 0, "0.317"),
                     ("bleeding site splenic artery", 1, 0, "1"), ("bleeding site pancreaticoduodenal artery", 1, 0, "1"),
                     ("embolism conservative treatment", 13, 2, "0.222"), ("embolism site common hepatic artery", 30, 17, "0.056"),
                     ("embolism site stump of GDA", 1, 0, "1"), ("embolism site SMA", 7, 0, "0.183"),
                     ("embolism site proper hepatic artery", 5, 2, "1"), ("embolism site right hepatic artery", 2, 1, "1"),
                     ("embolism site left hepatic artery", 2, 1, "1"), ("embolism site left gastric artery", 6, 1, "0.669"),
                     ("embolism site splenic artery", 1, 0, "1"), ("embolism site pancreaticoduodenal artery", 1, 0, "1"),
                     ("angiographic sign negative", 15, 1, "0.059"), ("contrast medium overflow", 17, 14, "0.011"),
                     ("pseudoaneurysm", 20, 8, "1"), ("vessel stenosis", 12, 6, "0.559"),
                     ("stump of GDA sign", 7, 1, "0.438"), ("suspicious contrast agent staining", 2, 0, "1"),
                     ("pseudoaneurysm on follow-up CT", 3, 0, "0.559"), ("melena or hematemesis", 24, 9, "1"),
                     ("sentinel bleeding", 41, 15, "1"), ("hemorrhagic shock", 20, 14, "0.027")]:
    yn(lab, a, b, p, notes="multiple-response block; one test per row")
tab("strategy of embolization targeted / empiric / none", [[39, 8, 17], [19, 3, 2]], "0.18", src="table 3")
for lab, a, b, p in [("embolic material coils", 40, 20, "0.075"), ("embolic material stent", 7, 1, "0.438"),
                     ("embolic material gelatin sponges", 3, 1, "1"), ("embolic material NBCA", 1, 1, "0.473")]:
    yn(lab, a, b, p)
tab("number of open abdominal surgeries 0 / 1 / 2", [[41, 21, 2], [10, 11, 3]], "0.068", src="table 3")
yn("technical success", 60, 21, "0.385")
yn("clinical success", 46, 7, "< 0.001")
yn("re-bleeding", 14, 6, "0.779")

# ---------------------------------------------------------------- 57
paper(57, "medicine (oncology, ctDNA and immunotherapy)", "not_counts", 0, 0,
      note="log-rank, Cox, Mann-Whitney and Kruskal-Wallis on ctDNA levels (continuous); Table 1 response counts without a test")

# ---------------------------------------------------------------- 58
paper(58, "biology (pancreatic cancer cell lines)", "not_counts", 0, 0,
      note="t-test, Mann-Whitney, ANOVA, Wilcoxon on expression (continuous)")

# ---------------------------------------------------------------- 59
paper(59, "medicine (geriatrics, osteoporosis and anemia)", "counts")
ctx(software="SPSS 27.0 and R 4.5.2", test=AS, method="unspecified", stat="chisq",
    quote="Group comparisons across BMI categories were performed using one-way ANOVA, the Kruskal–Wallis test, the chi-square test, or Fisher’s exact test, as appropriate. | Group comparisons were performed using one-way ANOVA, the Kruskal–Wallis test, the chi-square test, or Fisher’s exact test, as appropriate.",
    loc="methods|table footnote", groups=("UW", "NW", "OW", "OB"), n=(48, 196, 75, 32), src="table 1")
ynk("anemia by BMI category", [37, 84, 25, 10], p="<0.001")
tab("treatment conservative / surgical by BMI category", [[11, 35, 14, 7], [37, 161, 61, 25]], "0.845",
    orient="rows: conservative / surgical; columns: UW / NW / OW / OB")
ynk("hypertension by BMI category", [20, 90, 41, 22], p="0.052")
ynk("diabetes by BMI category", [6, 25, 12, 11], p="0.031")
ynk("documented CKD by BMI category", [1, 3, 2, 0], p="0.778")
ynk("cardiovascular disease by BMI category", [42, 150, 63, 22], p="0.114")
ynk("cerebrovascular disease by BMI category", [26, 84, 41, 15], p="0.251")
ctx(quote="Comparisons between patients with and without anemia were performed using the independent-samples t test, Mann–Whitney U-test, chi-square test, or Fisher’s exact test, as appropriate.",
    loc="methods", groups=("anemia", "non-anemia"), n=(156, 195), src="table 4")
tab("BMI categories NW / UW / OW / OB, anemia vs non-anemia", [[84, 37, 25, 10], [112, 11, 50, 22]], "<0.001")
tab("treatment conservative / surgical, anemia vs non-anemia", [[28, 128], [39, 156]], "0.627")
yn("hypertension", 80, 93, "0.504")
yn("diabetes", 29, 25, "0.137")
yn("documented CKD", 6, 0, "0.007")
yn("cardiovascular disease", 128, 149, "0.198")
yn("cerebrovascular disease", 80, 86, "0.181")

# ---------------------------------------------------------------- 60
paper(60, "remote sensing (water quality, deep learning)", "not_counts", 0, 0, note="no statistical test on counts; goodness of fit only as R2")

# ---------------------------------------------------------------- 61
paper(61, "medicine (paediatrics, Mycoplasma pneumonia)", "counts",
      note="Table 1 unmatched cohort tested (matched cohort: SMD only); Table 2 binary outcome p-values look like logistic regression (footnote: ORs from logistic regression; 0.046 for 26/299 vs 41/299 does not fit chi-square or Fisher) and are not recorded")
ctx(software="not stated", test=AS, method="unspecified", stat="chisq",
    quote="Categorical variables were expressed as frequencies and proportions and compared using Chi-square or Fisher’s exact tests, as appropriate.",
    loc="methods", groups=("early initiation", "late initiation"), n=(482, 420), src="table 1 (unmatched)")
yn("male", 250, 210, "0.48")
yn("macrolide-resistant M. pneumoniae", 418, 372, "0.29")
yn("IVIG use", 48, 46, "0.72")
yn("bilateral lung involvement", 196, 138, "0.01")
yn("pleural effusion", 68, 54, "0.63")
yn("asthma or allergic disease", 32, 22, "0.27")
yn("other non-severe chronic respiratory history", 9, 7, "0.78")
yn("cardiovascular disease", 5, 4, "0.78")

# ---------------------------------------------------------------- 62
paper(62, "psychology (Down syndrome, autism traits)", "not_counts", 0, 0, note="Wilcoxon rank-sum tests of site differences on scale scores (continuous); robust regression")

# ---------------------------------------------------------------- 63
paper(63, "public health (adolescents, screen time)", "counts", note="Table 2 score grades by screen time: counts without a test")
ctx(software="SPSS 22", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Comparison between these groups was done using the independent student t-test for continuous variables and the Chi-square test for categorical variables.",
    loc="methods", groups=("<10 hours", ">10 hours"), n=(227, 142), src="table 1")
yn("male", 31, 142, "<0.05", notes="all 142 high-screen-time adolescents are male as printed")

# ---------------------------------------------------------------- 64
paper(64, "medicine (oncology, breast cancer body composition)", "not_counts", 0, 0,
      note="chi-square named in methods only; results are paired t / Wilcoxon on continuous data and Spearman correlations")

# ---------------------------------------------------------------- 65
paper(65, "medicine (respiratory, asthma registry)", "counts",
      note="Table 3: ACT control levels (3 groups) within ICS users and within non-ICS users; one test per variable and stratum")
ctx(software="not stated", test=AS, method="unspecified", stat="chisq",
    quote="Group differences were evaluated using analysis of variance, Mann–Whitney U tests or Kruskal–Wallis tests, and chi-squared or Fisher's exact tests according to data distribution.",
    loc="methods", src="table 3")
ICS = (446, 202, 143); NON = (3227, 4844, 2582)
def two(label, y1, p1, y2, p2, n1=ICS, n2=NON):
    ctx(groups=("ACT>=20", "ACT 16-19", "ACT<=15"))
    ynk(label + ", ICS users", y1, n=n1, p=p1)
    ynk(label + ", non-ICS users", y2, n=n2, p=p2)
two("female", [239, 125, 81], "0.143", [1856, 2695, 1386], "0.014")
two("VAS>=40", [49, 68, 70], "<0.001", [770, 1987, 1460], "<0.001", (433, 190, 140), (3075, 4512, 2467))
two("CET>=12", [28, 50, 63], "<0.001", [412, 1700, 1304], "<0.001", (211, 103, 76), (1319, 2854, 1601))
two("LCQ<15", [39, 59, 80], "<0.001", [483, 1444, 1336], "<0.001", (225, 105, 106), (1539, 3004, 1729))
ctx(groups=("ACT>=20", "ACT 16-19", "ACT<=15"))
tab("smoking current or former / never or passive, ICS users", [[87, 42, 50], [359, 160, 93]], "<0.001",
    orient="rows: current or former / never or passive; columns: ACT>=20 / 16-19 / <=15")
tab("smoking current or former / never or passive, non-ICS users", [[603, 1256, 756], [2623, 3588, 1826]], "<0.001",
    orient="rows: current or former / never or passive; columns: ACT>=20 / 16-19 / <=15")
for lab, y1, p1, y2, p2 in [
    ("comorbidities", [233, 89, 78], "0.089", [1059, 1895, 1195], "<0.001"),
    ("allergic rhinitis", [192, 57, 52], "0.001", [764, 849, 625], "<0.001"),
    ("COPD", [20, 22, 21], "<0.001", [99, 501, 359], "<0.001"),
    ("hypertension", [24, 15, 14], "0.166", [158, 322, 275], "<0.001"),
    ("dermatitis", [29, 8, 2], "0.038", [108, 100, 72], "0.002"),
    ("OSAS", [47, 10, 20], "0.014", [194, 191, 190], "<0.001"),
    ("GERD", [33, 5, 13], "0.022", [138, 185, 121], "0.191"),
    ("sinusitis", [17, 9, 8], "0.653", [63, 79, 53], "0.359"),
    ("diabetes", [9, 7, 5], "0.366", [59, 108, 95], "<0.001"),
    ("CHD", [2, 1, 5], "0.012", [26, 102, 88], "<0.001"),
    ("bronchiectasis", [11, 7, 7], "0.308", [38, 141, 68], "<0.001"),
    ("thyroid disease", [7, 0, 3], "0.086", [29, 42, 18], "0.667"),
    ("nasal polyp", [8, 2, 2], "0.921", [22, 20, 13], "0.255"),
    ("other comorbidities", [15, 13, 9], "0.138", [118, 356, 183], "<0.001"),
    ("history of exposure", [44, 20, 14], "0.999", [275, 332, 276], "<0.001"),
    ("exposure dust or allergens", [26, 10, 8], "0.903", [163, 186, 139], "0.003"),
    ("exposure harmful gas", [11, 6, 4], "0.868", [76, 75, 73], "<0.001"),
    ("exposure biofuel smoke", [4, 2, 0], "0.732", [19, 30, 33], "0.003"),
    ("exposure others", [1, 0, 0], "1.000", [10, 8, 7], "0.382"),
    ("allergy", [112, 49, 41], "0.620", [533, 535, 448], "<0.001"),
    ("allergy to inhalant allergens", [49, 25, 19], "0.722", [232, 203, 163], "<0.001"),
    ("food allergy", [35, 12, 17], "0.131", [129, 137, 73], "0.007"),
    ("drug allergy", [31, 12, 13], "0.525", [145, 162, 154], "<0.001"),
    ("allergy others", [7, 0, 1], "0.163", [7, 6, 6], "0.463"),
    ("family history", [78, 23, 19], "0.105", [401, 434, 274], "<0.001"),
    ("family history asthma", [49, 18, 11], "0.450", [264, 316, 198], "0.014"),
    ("family history allergic rhinitis", [37, 8, 6], "0.055", [149, 108, 88], "<0.001"),
    ("family history eczema", [18, 4, 4], "0.410", [59, 35, 28], "<0.001")]:
    two(lab, y1, p1, y2, p2)
ctx(groups=("ACT>=20", "ACT 16-19", "ACT<=15"))
for lab, c, p in [("FEV1 pred % >=80 / <80, ICS users", [[143, 49, 21], [132, 77, 95]], "<0.001"),
                  ("FEV1 pred % >=80 / <80, non-ICS users", [[1106, 1570, 523], [1022, 2108, 1485]], "<0.001"),
                  ("FEV1/FVC >=70 / <70, ICS users", [[122, 51, 32], [149, 71, 82]], "0.008"),
                  ("FEV1/FVC >=70 / <70, non-ICS users", [[1198, 1611, 628], [869, 1826, 1322]], "<0.001"),
                  ("blood Eos <150 / 150-300 / >=300 per uL, ICS users", [[27, 14, 19], [16, 11, 14], [28, 13, 19]], "0.954"),
                  ("blood Eos <150 / 150-300 / >=300 per uL, non-ICS users", [[232, 479, 296], [130, 222, 130], [173, 299, 243]], "0.034"),
                  ("FENO <25 / 25-49 / >=50 ppb, ICS users", [[52, 10, 12], [47, 16, 14], [36, 23, 22]], "0.024"),
                  ("FENO <25 / 25-49 / >=50 ppb, non-ICS users", [[269, 263, 173], [239, 222, 157], [287, 360, 275]], "0.007")]:
    tab(lab, c, p, orient="rows: levels as printed; columns: ACT>=20 / 16-19 / <=15")
two("increase of TIgE (>=100 kU/L)", [11, 5, 11], "0.911", [68, 84, 94], "0.883", (18, 7, 16), (126, 161, 184))

# ---------------------------------------------------------------- 66
paper(66, "medicine (orthopaedics, deep vein thrombosis)", "counts",
      note="Tables 1-2: P for categorical variables, test not named (methods name only R, LASSO, logistic regression, Hosmer-Lemeshow)")
ctx(software="R 4.4.2", test="test not named (methods name no test for group comparisons)", method="unspecified", stat="chisq",
    quote="none", groups=("non-thrombosis", "thrombosis"), n=(456, 69), src="table 1")
tab("sex male / female", [[208, 248], [22, 47]], "0.044")
tab("BMI <25 / >=25", [[323, 133], [50, 19]], "0.892")
yn("smoking history", 78, 4, "0.026")
tab("education illiterate / primary / secondary / college", [[42, 158, 195, 61], [16, 16, 29, 8]], "0.004")
tab("diagnosis fracture / joint disease / trauma / other", [[174, 105, 148, 29], [17, 19, 30, 3]], "0.107")
ctx(src="table 2")
for lab, a, b, p in [("coronary heart disease", 58, 3, "0.069"), ("pulmonary heart disease", 17, 3, "0.737"),
                     ("hypertension", 176, 30, "0.521"), ("hyperlipidemia", 5, 3, "0.075"), ("constipation", 22, 12, "0.001"),
                     ("diabetes mellitus", 83, 13, "1.000"), ("prior DVT", 2, 6, "< 0.001"), ("hypercoagulable state", 0, 1, "0.131"),
                     ("other congenital/acquired thrombophilia", 3, 3, "0.032"), ("bed rest > 72 h", 27, 12, "0.002"),
                     ("bed rest < 72 h", 109, 22, "0.201"), ("peripheral arterial disease", 29, 8, "0.128"),
                     ("venous insufficiency", 4, 0, "1.000"), ("pulmonary infection", 1, 0, "1.000"),
                     ("other systemic diseases", 119, 17, "0.912"), ("corticosteroid therapy", 1, 0, "1.000"),
                     ("malignant tumor", 14, 2, "1.000"), ("major surgery < 1 month", 5, 10, "< 0.001"),
                     ("central venous catheter", 3, 1, "0.432"), ("immobilization < 1 month", 6, 3, "0.102"),
                     ("acute heart failure < 1 month", 2, 1, "0.345"), ("elective joint replacement < 1 month", 3, 2, "0.131"),
                     ("hip/pelvic/lower limb fracture < 1 month", 100, 23, "0.053")]:
    yn(lab, a, b, p)

# ---------------------------------------------------------------- 67
paper(67, "public health (adolescents, physical activity)", "no_counts", 1, 0,
      note="chi-square of weight status by sex printed with percentages only; 69.4% of 191 girls is not an integer count, so the counts cannot be rebuilt; sizes row")
sizes("Chi-square test, normal weight / overweight, boys (n=176) vs girls (n=191) (2x2); statistic printed as 2654, p = 0.103",
      2, 2, 367, method="asymptotic", software="SPSS 25.0",
      quote="Student’s t-test for independent samples and chi-square were used to detect differences between boys and girls.", loc="methods",
      notes="only percentages printed (61.4% / 69.4% normal weight)")

# ---------------------------------------------------------------- 68
paper(68, "medicine (reproductive medicine, miscarriage)", "counts",
      note="Tables 1-4 and 6 by age stratum; exact_stat from the stated rule (Fisher when n < 40, expected < 1 or an observed cell <= 1); 3 N/A cells not tested")
ctx(software="SPSS 25.0", test="Chi-square test or Fisher exact test (Fisher when n < 40, expected count < 1 or observed count <= 1)",
    method="unspecified", rule=rule_68,
    quote="We used the Chi-square test or Fisher’s exact test to compare the frequencies and proportions. | Fisher’s exact test was employed instead of the Chi-square test when the total sample size was < 40, or when any expected cell count was < 1, or when any observed cell count was ≤ 1.",
    loc="methods", groups=("euploid SM", "aneuploid SM"))
for tno, age, n, vals in [
    (1, "<35 y", (513, 274), [("nulligravida", 381, 187, "0.073"), ("prior induced abortion", 50, 30, "0.595"), ("prior live birth", 82, 57, "0.091"),
                              ("tubal factor", 193, 121, "0.069"), ("ovulation disorder", 87, 39, "0.290"), ("tubal and ovulation disorder", 75, 30, "0.132"),
                              ("male factors", 80, 41, "0.823"), ("other cause", 78, 43, "0.851"), ("FET natural vs HRT", 96, 87, "< 0.001"),
                              ("agonist protocol", 263, 142, "0.881"), ("antagonist protocol", 136, 78, "0.557"), ("mild stimulation protocol", 114, 54, "0.412"),
                              ("embryo quality high vs low", 200, 104, "0.777"), ("day 5 vs day 6 embryo", 286, 106, "< 0.001")]),
    (2, "35-37 y", (131, 95), [("nulligravida", 62, 50, "0.431"), ("prior induced abortion", 28, 17, "0.518"), ("prior live birth", 41, 28, "0.769"),
                               ("tubal factor", 72, 47, "0.414"), ("ovulation disorder", 9, 8, "0.686"), ("tubal and ovulation disorder", 19, 11, "0.517"),
                               ("male factors", 21, 19, "0.429"), ("other cause", 10, 10, "0.449"), ("FET natural vs HRT", 49, 37, "0.814"),
                               ("agonist protocol", 54, 37, "0.814"), ("antagonist protocol", 39, 36, "0.200"), ("mild stimulation protocol", 38, 22, "0.326"),
                               ("embryo quality high vs low", 54, 34, "0.408"), ("day 5 vs day 6 embryo", 55, 46, "0.337")]),
    (3, ">=38 y", (75, 98), [("nulligravida", 30, 46, "0.362"), ("prior induced abortion", 11, 14, "0.944"), ("prior live birth", 34, 38, "0.386"),
                             ("tubal factor", 39, 61, "0.175"), ("ovulation disorder", 2, 2, "1.000"), ("tubal and ovulation disorder", 6, 3, "0.313"),
                             ("male factors", 14, 17, "0.803"), ("other cause", 14, 15, "0.561"), ("FET natural vs HRT", 23, 29, "0.879"),
                             ("agonist protocol", 13, 24, "0.255"), ("antagonist protocol", 30, 35, "0.564"), ("mild stimulation protocol", 32, 39, "0.704"),
                             ("embryo quality high vs low", 19, 34, "0.186"), ("day 5 vs day 6 embryo", 32, 35, "0.352")])]:
    for lab, a, b, p in vals:
        yn(f"{lab}, age {age}", a, b, p, n=n, src=f"table {tno}")
for age, n, vals in [("<35 y", (513, 274), [("hCG positive", 403, 223, "0.397"), ("biochemical pregnancy loss", 82, 36, "0.297"), ("early miscarriage", 28, 16, "0.839"), ("late miscarriage", 10, 6, "0.804"), ("live birth", 283, 165, "0.194")]),
                     ("35-37 y", (131, 95), [("hCG positive", 95, 73, "0.482"), ("biochemical pregnancy loss", 32, 15, "0.121"), ("early miscarriage", 12, 7, "0.621"), ("late miscarriage", 1, 1, "1.000"), ("live birth", 50, 50, "0.038")]),
                     (">=38 y", (75, 98), [("hCG positive", 49, 63, "0.899"), ("biochemical pregnancy loss", 20, 16, "0.098"), ("early miscarriage", 8, 8, "0.576"), ("late miscarriage", 1, 0, "0.457"), ("live birth", 20, 39, "0.072")])]:
    for lab, a, b, p in vals:
        yn(f"{lab}, age {age}", a, b, p, n=n, src="table 4")
for age, n, vals in [("<35 y", (120, 58), [("positive maternal factor", 59, 22, "0.211"), ("uterine anatomy", 6, 0, "0.182"), ("adenomyosis", 24, 13, "0.671"), ("thyroid dysfunction", 20, 5, "0.159"), ("antiphospholipid antibodies", 5, 3, "0.836"), ("obesity", 6, 2, "0.517")]),
                     ("35-37 y", (45, 23), [("positive maternal factor", 22, 12, "0.798"), ("uterine anatomy", 2, 0, "0.531"), ("adenomyosis", 11, 6, "0.882"), ("thyroid dysfunction", 8, 5, "0.750"), ("antiphospholipid antibodies", 2, 1, "1.000")]),
                     (">=38 y", (29, 24), [("positive maternal factor", 16, 11, "0.498"), ("adenomyosis", 13, 6, "0.160"), ("thyroid dysfunction", 3, 3, "1.000"), ("antiphospholipid antibodies", 2, 3, "0.649")])]:
    for lab, a, b, p in vals:
        yn(f"{lab}, women with subsequent loss, age {age}", a, b, p, n=n, src="table 6")

# ---------------------------------------------------------------- 69
paper(69, "medicine (neurology, ischemic stroke)", "counts", note="Table 1 training set; Table 2 logistic regression not counted")
ctx(software="SPSS 27.0, R 4.3.3 and Python", test="Chi-squared test", method="asymptotic", stat="chisq",
    quote="Nominal variables were presented as frequency (%), and chi-squared tests were used.", loc="methods",
    groups=("non-END", "END"), n=(286, 130), src="table 1")
for lab, a, b, st, p in [("male", 214, 93, "2.07", "0.355"), ("hypertension", 184, 86, "1.30", "0.719"), ("diabetes", 89, 51, "2.63", "0.105"),
                         ("CAD", 47, 19, "0.22", "0.638"), ("smoking", 95, 38, "0.65", "0.419"), ("dyslipidemia", 41, 12, "2.10", "0.148"),
                         ("LAA", 134, 107, "46.10", "<0.001"), ("A-fib", 23, 10, "0.02", "0.903"), ("thrombolysis", 14, 1, "4.38", "0.036"),
                         ("thrombectomy", 39, 17, "0.024", "0.877")]:
    yn(lab, a, b, p, statistic=f"χ2 = {st}")

# ---------------------------------------------------------------- 70
paper(70, "dermatology (scalp lipidomics and microbiome)", "not_counts", 0, 0, note="Mann-Whitney / Wilcoxon on lipid abundances (continuous)")

# ---------------------------------------------------------------- 71
paper(71, "medicine (geriatrics, dementia, RCT)", "counts")
ctx(software="SPSS 27.0", test="Chi-squared test", method="asymptotic", stat="chisq",
    quote="Count data are analyzed by using the chi-squared tests.", loc="table footnote",
    groups=("RT+MBSR", "RT"), n=(58, 56), src="table 1")
tab("sex male / female", [[34, 24], [31, 25]], "0.850")
tab("education primary / secondary and above", [[37, 21], [34, 22]], "0.847")
tab("marital status married / divorced or widowed", [[38, 20], [32, 24]], "0.442")
tab("residence urban / rural", [[44, 14], [46, 10]], "0.493")
tab("MCI / mild dementia", [[29, 29], [29, 27]], "1.000")

# ---------------------------------------------------------------- 72
paper(72, "medicine (geriatric cardiology, machine learning)", "counts",
      note="Table 1 derivation vs validation; Table 2 by three outcomes. Table 2 has many inconsistencies: several printed p-values do not fit the counts (sex by LOS 97/212 vs 138/240, p = .626); the stroke and CKD rows of the died/survived columns look swapped (their sums match the other variable); LOS stroke and CKD rows do not sum to the Table 1 totals; readmission hypertension 74 (80.6) and smoking 79 (21) do not fit n = 340. Counts copied as printed.")
ctx(software="SPSS 25.0", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Between-group comparisons for continuous variables employed the Mann–Whitney U test, while categorical variables are presented as frequencies and percentages, with differences assessed using the chi-square (χ2) test.",
    loc="methods", groups=("derivation", "validation"), n=(318, 134), src="table 1")
tab("sex male / female", [[166, 152], [69, 65]], ".89")
yn("smoking", 65, 32, ".416")
yn("diabetes", 145, 53, ".237")
yn("hypertension", 256, 112, ".442")
yn("atrial fibrillation", 107, 48, ".657")
yn("stroke", 158, 57, ".165")
yn("chronic kidney disease", 103, 44, ".926")
tab("Killip class I / II / III / IV", [[57, 67, 161, 33], [21, 42, 56, 15]], ".112")
ctx(quote="Between-group comparisons for continuous variables employed the Mann–Whitney U test, while categorical variables are presented as frequencies and percentages, with differences assessed using the chi-square (χ2) test. | Comparisons were performed between normal outcomes and adverse outcomes using t-test for continuous data and chi-square for categorical data.",
    loc="methods|table footnote", src="table 2")
for out, gs, n, sex, rows, killip, kp in [
    ("length of stay", ("LOS <8 days", "LOS >8 days"), (212, 240), ([[97, 115], [138, 102]], ".626"),
     [("smoking", 56, 41, ".157"), ("hypertension", 160, 208, ".556"), ("diabetes mellitus", 77, 121, ".642"), ("atrial fibrillation", 73, 82, ".478"),
      ("chronic kidney disease", 97, 93, ".675"), ("stroke", 54, 118, ".954")], [[39, 49, 111, 13], [39, 60, 106, 35]], ".783"),
    ("readmission", ("readmission", "no readmission"), (112, 340), ([[62, 50], [173, 167]], ".409"),
     [("smoking", 18, 79, ".962"), ("hypertension", 94, 74, ".179"), ("diabetes mellitus", 50, 148, ".002"), ("atrial fibrillation", 44, 111, ".406"),
      ("chronic kidney disease", 45, 102, ".492"), ("stroke", 64, 151, ".439")], [[19, 28, 51, 14], [59, 81, 166, 34]], ".022"),
    ("in-hospital mortality", ("died", "survived"), (17, 435), ([[10, 7], [225, 210]], ".164"),
     [("smoking", 1, 96, ".834"), ("hypertension", 16, 352, ".738"), ("diabetes mellitus", 7, 191, ".002"), ("atrial fibrillation", 9, 146, ".356"),
      ("chronic kidney disease", 7, 208, ".506"), ("stroke", 12, 135, ".515")], [[2, 2, 8, 5], [76, 107, 209, 43]], ".361")]:
    ctx(groups=gs, n=n)
    tab(f"sex male / female by {out}", sex[0], sex[1])
    for lab, a, b, p in rows:
        extra = None
        if out == "readmission" and lab == "hypertension":
            extra = "74 (80.6) printed; 80.6% of 340 is 274"
        if out == "readmission" and lab == "smoking":
            extra = "79 (21) printed; 79/340 is 23.2%"
        if out == "in-hospital mortality" and lab in ("chronic kidney disease", "stroke"):
            extra = "died/survived CKD and stroke rows look swapped (sums 215 and 147)"
        yn(f"{lab} by {out}", a, b, p, notes=extra)
    tab(f"Killip class I-IV by {out}", killip, kp)

# ---------------------------------------------------------------- 73
paper(73, "information science (technology acceptance, SEM)", "not_counts", 0, 0, note="chi-square only as SEM / CFA fit statistic")

# ---------------------------------------------------------------- 74
paper(74, "medicine (allergy, penicillin allergy labels)", "counts", note="research letter with original data; Table 1")
ctx(software="R 4.5.0", test="Chi-squared test or Fisher exact test (not stated which)", method="unspecified", stat="chisq",
    quote="Categorical variables were compared using the chi‐squared test or Fisher's exact test.", loc="methods",
    groups=("Mainland China", "Hong Kong"), n=(67, 742), src="table 1")
yn("mucocutaneous index reaction", 26, 664, "< 0.001")
yn("respiratory index reaction", 4, 24, "0.280")
yn("cardiovascular index reaction", 32, 46, "< 0.001")
yn("other index reaction", 5, 8, "0.003")

# ---------------------------------------------------------------- 75
paper(75, "medicine (geriatric pharmacotherapy)", "counts",
      note="Table 3 Mann-Whitney on numbers of problems per patient (0-4) without per-level counts, not counted; Tables 4-5 Poisson regression")
ctx(software="SPSS 26", test="Pearson chi-square test", method="asymptotic", stat="chisq",
    quote="Comparisons between outpatient and hospitalized patients were performed using Pearson’s chi-square test for categorical variables and the Mann–Whitney U test for non-normally distributed numerical variables. | p-values were calculated using chi-square tests or Mann–Whitney U tests, as appropriate.",
    loc="methods|table footnote", groups=("outpatient", "hospitalization"), n=(73, 84), src="table 1")
tab("sex male / female", [[34, 39], [48, 36]], "0.186")
tab("age group 60-69 / 70-79 / >=80", [[36, 25, 12], [30, 30, 24]], "0.119")
for lab, a, b, p in [("hypertension", 39, 53, "0.220"), ("type 2 diabetes", 25, 29, "0.971"), ("chronic kidney disease", 9, 19, "0.093"),
                     ("cardiovascular disease", 13, 22, "0.208"), ("cognitive impairment or dementia", 6, 13, "0.164"),
                     ("falls in previous year", 7, 16, "0.095"), ("multimorbidity", 39, 54, "0.167"), ("polypharmacy", 27, 44, "0.053"),
                     ("hyperpolypharmacy", 4, 10, "0.159")]:
    yn(lab, a, b, p)
ctx(quote="Pearson’s chi-square test was used to compare the prevalence of Beers-defined potentially inappropriate medication, STOPP-defined potentially inappropriate prescribing, START-defined potential prescribing omission, and overall medication safety gaps between outpatient and hospitalized patients. | p-values were calculated using Pearson’s chi-square test.",
    src="table 2")
for lab, a, b, p in [("Beers-defined PIM", 40, 33, "0.052"), ("STOPP-defined PIP", 43, 35, "0.031"), ("START-defined PPO", 31, 52, "0.015"),
                     ("overall medication safety gaps", 56, 68, "0.515")]:
    yn(lab, a, b, p)

# ---------------------------------------------------------------- 76
paper(76, "veterinary science (amphibian disease, microbiome)", "not_counts", 0, 0, note="Mann-Whitney / Wilcoxon on water parameters and alpha diversity (continuous)")

# ---------------------------------------------------------------- 77
paper(77, "medicine (haematology, lymphoma subtypes)", "counts", n_tests="~7",
      note="Table 2 Fisher tests read from Table 1 counts (N1 column all zero, dropped); Table 3 Pearson chi-square vs Western cohorts: Western counts only in pie charts (Figure 2A), sizes rows; per-subtype Fisher tests of the Figure 2A bar chart not counted (no counts)")
ctx(software="SPSS 25", test="Fisher exact test", method="exact", stat="prob",
    quote="The LymphGen distributions among different DLBCL cohorts and various entities were statistically analyzed using the Pearson χ2 test or the Fisher exact test, with the strengths of associations quantified by calculating the ϕ-coefficient or Cramér V coefficient.",
    loc="methods|table header", groups=("DLBCL-NOS", "other entity"), src="table 1 / table 2")
tab("LymphGen subtype (A53, BN2, EZB, MCD, ST2, composite, other), DLBCL-NOS (n=123) vs PCNS-DLBCL (n=77)",
    [[18, 7, 4, 31, 9, 2, 52], [3, 2, 1, 54, 1, 2, 14]], "<0.001",
    orient="rows: DLBCL-NOS / PCNS-DLBCL; columns: A53, BN2, EZB, MCD, ST2, composite, other (N1 all zero, dropped)")
tab("LymphGen subtype, DLBCL-NOS (n=123) vs EBV-positive DLBCL (n=7)",
    [[18, 7, 4, 31, 9, 2, 52], [0, 0, 0, 1, 3, 1, 2]], "0.045",
    orient="rows: DLBCL-NOS / EBV-positive DLBCL; columns: A53, BN2, EZB, MCD, ST2, composite, other (N1 all zero, dropped)")
for lab, n in [("SNUH (n=123) vs all Western cohorts (n=1497)", 1620), ("SNUH vs NCI (n=525)", 648), ("SNUH vs MSKCC (n=396)", 519),
               ("SNUH vs Harvard (n=304)", 427), ("SNUH vs BCCA (n=272)", 395)]:
    sizes(f"Pearson chi-square test, LymphGen subtype distribution (8 categories), {lab}", 8, 2, n, method="asymptotic",
          software="SPSS 25", quote="The subtype distributions of our cohort and the Western cohorts differed significantly, as indicated by the Pearson χ2 test and Cramér’s V coefficient",
          loc="results text|table header", notes="Western cohort counts only as pie charts (Figure 2A); printed p < 0.001; k = 8 subtypes as listed in Table 3 (A53, BN2, EZB, MCD, ST2, N1, other, composite)",
          avail="not stated")

# ---------------------------------------------------------------- 78
paper(78, "veterinary science (tortoise blood gas)", "not_counts", 0, 0, note="Mann-Whitney on blood gas analytes (continuous); descriptive reference intervals")

# ---------------------------------------------------------------- 79
paper(79, "medicine (paediatric ophthalmology, epiblepharon)", "counts",
      note="Table 3 subgroup denominators: the percentages fit denominators that differ from the Table 2 subgroup sizes for some non-epiblepharon age groups (for example 2 (12.5%) gives 16, Table 2 gives 15); the percentage-implied denominators sum to the group totals and are used")
ctx(software="SPSS 25.0", test=AS, method="unspecified", stat="chisq",
    quote="Categorical variables were compared using the chi-square test or Fisher’s exact test.", loc="methods",
    groups=("epiblepharon", "non-epiblepharon"), n=(100, 100), src="table 1")
tab("sex male / female", [[54, 46], [42, 58]], "0.119")
tab("obesity index category non-obese / mild / moderate / severe", [[85, 6, 6, 3], [88, 5, 6, 1]], "0.767")
yn("obesity by paediatric percentiles", 11, 11, "1.000")
ctx(src="table 3")
for lab, a, b, n, p, nt in [("3-4 y male", 0, 2, (11, 16), "0.499", "non-epiblepharon n = 16 from 2 (12.5%); Table 2 gives 15"),
                            ("3-4 y female", 0, 2, (14, 17), "0.488", "non-epiblepharon n = 17 from 2 (11.8%); Table 2 gives 16"),
                            ("5-6 y male", 1, 1, (16, 10), "1.000", "non-epiblepharon n = 10 from 1 (10.0%); Table 2 gives 11"),
                            ("5-6 y female", 2, 0, (15, 19), "0.199", "n from Table 2"),
                            ("7-8 y male", 1, 1, (15, 6), "0.500", "n from Table 2"),
                            ("7-8 y female", 0, 2, (10, 10), "0.474", "non-epiblepharon n = 10 from 2 (20.0%); Table 2 gives 11"),
                            ("9-10 y male", 2, 0, (6, 5), "0.455", "n from Table 2"),
                            ("9-10 y female", 1, 1, (6, 11), "1.000", "n from Table 2"),
                            ("11-13 y male", 3, 0, (6, 5), "0.182", "n from Table 2"),
                            ("3-13 y male", 7, 4, (54, 42), "0.751", None),
                            ("3-13 y female", 4, 7, (46, 58), "0.751", None)]:
    yn(f"obesity (BMI >= 95th percentile), {lab}", a, b, p, n=n, notes=nt)

# ---------------------------------------------------------------- 80
paper(80, "medicine (lung transplantation, smoking)", "counts", n_tests=24,
      note="Table 3: shisha 4 (11), other 18 (14) and 'close family do not smoke' 202 (44) have unknown denominators (percentages do not fit n = 497): counted, not recorded; Table 3 males 10 + 283 = 293, not 296; Table 4 logistic regression")
ctx(software="R 4.3.2", test="Pearson chi-square test", method="asymptotic", stat="chisq",
    quote="The groups and sub-groups were compared by applying the Mann-Whitney or Kruskal-Wallis test for continuous variables, depending on the number of groups, and Pearson's chi-square test for categorical variables.",
    loc="methods", groups=("pre-Tx smokers", "never-smokers"), n=(524, 422), src="table 1")
tab("transplant center (10 centers)", [[43, 1, 114, 51, 151, 36, 30, 35, 13, 50], [13, 3, 114, 47, 116, 27, 10, 49, 20, 23]], "<0.01")
yn("males", 296, 184, "<0.01")
yn("living as a couple", 350, 266, "<0.01")
tab("job category (7 levels)", [[36, 102, 60, 15, 107, 136, 68], [30, 98, 44, 23, 63, 102, 62]], "<0.01")
for lab, a, b, p in [("reason COPD", 248, 16, "<0.01"), ("reason fibrosis", 141, 80, "<0.01"), ("reason cystic fibrosis", 28, 179, "<0.01"),
                     ("reason PAH", 79, 107, "<0.01"), ("reason other", 28, 40, "0.35")]:
    yn(lab, a, b, p)
ctx(groups=("smoking after Tx", "no smoking after Tx"), n=(27, 497), src="table 3")
tab("transplant center (10 centers), pre-Tx smokers", [[4, 0, 4, 2, 11, 1, 1, 2, 0, 2], [39, 1, 110, 49, 140, 35, 29, 33, 13, 48]], "0.78",
    notes="Le Plessis Robinson printed 4 (27)")
yn("males", 10, 283, "0.06", notes="10 + 283 = 293, overall column 296")
yn("living as a couple", 11, 339, "0.01")
for lab, a, b, p in [("reason COPD", 13, 235, "0.99"), ("reason fibrosis", 3, 138, "0.07"), ("reason cystic fibrosis", 7, 21, "<0.01"),
                     ("reason PAH", 4, 75, "0.99"), ("reason other", 0, 28, "0.05"),
                     ("manufactured cigarettes before Tx", 21, 422, "0.45"), ("hand-rolled cigarettes before Tx", 11, 80, "<0.01"),
                     ("small cigars/cigarillos before Tx", 1, 13, "0.99"), ("cigars before Tx", 0, 11, "0.66")]:
    yn(lab, a, b, p)

# ---------------------------------------------------------------- 81
paper(81, "medicine (neurosurgery, glioma resection)", "counts", n_tests=3, n_with=1,
      note="tables are images (literature review); GTR 47.4% vs 10.5% of 19 per group rebuilt (unique); GTR >10 cm3 subgroup (41.2% vs 0%, p = 0.008) control n not stated; GTR by year (p = 0.127) groups not stated")
ctx(software="not stated", test="Fisher exact test", method="exact", stat="prob",
    quote="Comparisons between groups included Mann–Whitney U-test for EOR and Fisher’s exact test for GTR.", loc="methods",
    groups=("IOUS", "matched control"), n=(19, 19))
raw("Fisher exact test, gross total resection IOUS vs matched controls (2x2)", [[9, 10], [2, 17]], "0.029",
    family="contingency_2xk", ds="rebuilt from percentages (47.4% and 10.5% of 19)", recon="9/19 = 47.4%, 2/19 = 10.5%; unique integers",
    notes="rows: IOUS (n=19) / control (n=19); columns: GTR yes / no")

# ---------------------------------------------------------------- 82
paper(82, "medicine (neurology, Parkinson disease cognition)", "counts",
      note="Table 2: in the sex and smoking rows the two count columns are in the order MCI, NC (percentages fit n = 301 first); recorded with the correct groups. Printed p-values carry footnote marks (0.0482) = 0.048, test 2)")
ctx(software="Python 3.6.8 and R 3.5.0", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Categorical variables were described as frequency [n (%)] and analyzed using the chi-square test. | Note: 1) Mann-Whitney U test; 2) Chi-square test.",
    loc="methods|table footnote", groups=("PD-NC", "PD-MCI"), n=(222, 301), src="table 2")
tab("age at entry <=65 / 66-75 / >75", [[83, 79, 60], [88, 138, 75]], "0.048")
tab("sex male / female", [[135, 87], [142, 159]], "0.003", notes="columns printed in the order MCI, NC (142 (47.2%) is of 301)")
tab("education level (4 levels)", [[9, 71, 103, 39], [24, 69, 194, 14]], "<0.001", notes="printed ＜0.001")
tab("years of education <=5 / 5-10 / >10", [[37, 108, 77], [44, 192, 65]], "0.001")
tab("smoking never / former / current", [[173, 31, 18], [263, 25, 13]], "0.016", notes="columns printed in the order MCI, NC (263 (87.4%) is of 301)")

# ---------------------------------------------------------------- 83
paper(83, "medicine (paediatric pulmonology, AI auscultation)", "no_counts", 3, 0,
      note="chi-square tests of wheeze recordings by age group and location, manual (n=271) vs AI (n=217): counts only in Figures 2-3; parents vs physicians quality test (p = 0.421) with percentages only and no denominators (no sizes row)")
ctx(software="SPSS 29.0.2.0", method="asymptotic",
    quote="Pearson’s chi-squared test was used to compare categorical variables related to respiratory sound recordings (yes/no quality; presence/absence of wheezes) across age groups and auscultation locations, when there was no more than 20% of the expected values less than 5. | The top p-value refers to the overall Pearson’s chi-square test (2 × 3)",
    loc="methods|figure legend")
sizes("Pearson chi-square test (2x3), age group of wheeze recordings, manual classification (n=271) vs AI model (n=217); p = 0.049", 3, 2, 488,
      notes="counts in Figure 2 only; same recordings classified by two methods")
sizes("Pearson chi-square test, auscultation location of wheeze recordings (4 locations), manual (n=271) vs AI (n=217); p = 0.987", 4, 2, 488,
      notes="counts in Figure 3 only; legend says 2 x 3 but four locations are listed")

# ---------------------------------------------------------------- 84
paper(84, "medicine (gastroenterology, ulcerative colitis, health records)", "counts",
      note="Table 1 chi-square (header 'χ2 (p)'); region colectomy column sums to 2235 of 2236; Tables 2-3 Cox regression")
ctx(software="Stata SE 18", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="χ2 (p)", loc="table header", groups=("colectomy", "no colectomy"), src="table 1")
tab("gender male / female", [[1341, 895], [15947, 15281]], "<0.0001")
tab("index of multiple deprivation 1-5", [[377, 358, 473, 496, 532], [5419, 5446, 6604, 6763, 6996]], "0.292")
tab("region (9 regions)", [[432, 126, 407, 85, 58, 109, 258, 466, 294], [4861, 1126, 5958, 1084, 744, 1617, 5524, 6476, 3838]], "<0.0001",
    notes="colectomy column sums to 2235, n = 2236")
tab("Charlson group 0 / 1 / 2", [[1340, 85, 811], [17669, 1081, 12478]], "<0.0001")
tab("age group 18-39 / 40-59 / 60-79 / >80", [[883, 722, 592, 39], [11261, 10792, 7694, 1481]], "<0.0001")

# ---------------------------------------------------------------- 85
paper(85, "medicine (paediatric pulmonology, Mycoplasma pneumonia)", "counts")
ctx(software="SPSS 22.0 and R 4.4.0", test="Fisher exact test", method="exact", stat="prob",
    quote="Categorical variables are presented as n (%) and were analyzed using Fisher’s exact test.", loc="methods",
    groups=("mucus plug", "no mucus plug"), n=(37, 51), src="table 1")
yn("sex male", 28, 28, "0.046")
yn("repeat bronchoscopy", 4, 0, "0.017")
yn("bronchial brushing", 27, 4, "0.000")
yn("biopsy forceps utilization", 18, 1, "0.000")

# ---------------------------------------------------------------- 86
paper(86, "bioinformatics (software protocol, ALDEx2)", "not_research", 0, 0,
      note="Current Protocols method article (article-type other); Wilcoxon posterior p-values per feature; no test on counts")

# ---------------------------------------------------------------- 87
paper(87, "medicine (paediatric thyroid cancer genomics)", "counts", n_tests="~9", n_with=1,
      note="Figure 1 is a JPEG of pie charts with counts per age band (read from src/img/87_fig1.jpg); only the RAS by age-band test has a printed p (text). Other mutation groups by age band: overall P per group not legible / not printed. Bethesda (X2 = 18.08) and histology (X2 = 4.64) tests: counts in supplementary tables S9-S10 (PDF, not read)")
ctx(software="not stated", test="Pearson chi-squared test (Fisher-Freeman-Halton as sensitivity check)", method="asymptotic", stat="chisq",
    quote="Associations among categorical variables (e.g. mutation group by age band) were tested with Pearson’s chi-squared test; Fisher’s exact (Fisher–Freeman–Halton for r × c tables) was used when expected cell counts were <5. | Overall P-value: Pearson χ2 (2 × 4); when expected counts were <5, the Fisher–Freeman–Halton exact test was used as a sensitivity check (results unchanged).",
    loc="methods|figure legend")
raw("Pearson chi-squared test, RAS mutation positive / negative by age band (0-8, 9-14, 15-18, 19-25 y) (2x4)",
    [[0, 7, 14, 27], [7, 97, 137, 74]], "< 0.001", family="contingency_2xk",
    ds="figure 1 image (pie charts, counts per age band), derived: age-band n minus RAS",
    notes="rows: RAS positive / negative (derived); columns: age 0-8 (n=7), 9-14 (n=104), 15-18 (n=151), 19-25 (n=101); 27/48 = 56.3% as in the text")

# ---------------------------------------------------------------- 88
paper(88, "medicine (trauma surgery, ultrasound)", "counts", n_tests=7, n_with=2,
      note="Table 5 CT vs E-FAST (largely the same patients, tested as independent groups); E-FAST vs no E-FAST tests (hemodynamic instability 50% vs 32.1%, ventilation, vasoactive drugs) have percentages that do not give unique counts of 149 / 53: counted, not recorded; E-FAST vs CXR sensitivity tests without counts")
ctx(software="SPSS v26, Minitab 21.2 and Excel 2010", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Chi-square tests were used for categorical variables and Mann-Whitney U tests for continuous variables.", loc="methods",
    groups=("CT imaging", "E-FAST"), n=(153, 149), src="table 5")
yn("comprehensive injury assessment, CT vs E-FAST", 153, 142, "<0.001")
yn("associated injuries detected, CT vs E-FAST", 98, 45, "<0.001")

# ---------------------------------------------------------------- 89
paper(89, "medicine (cardiology, RCT tricuspid regurgitation)", "counts", note="Table 1 baseline by 4 arms; outcome tables continuous")
ctx(software="SAS 9.1 and R 3.3.1", test=AS, method="unspecified", stat="chisq",
    quote="Baseline clinical and echocardiographic characteristics were compared in the two treatment groups using Student’s t-test or the Mann–Whitney U test for continuous variables and the chi-square test or Fisher’s exact test for categorical variables as appropriate.",
    loc="methods", groups=("carvedilol+empagliflozin", "carvedilol", "empagliflozin", "placebo"), n=(13, 14, 14, 15), src="table 1")
for lab, y, p in [("male sex", [5, 9, 6, 11], "0.187"), ("hypertension", [9, 9, 8, 9], "0.946"), ("diabetes", [2, 1, 2, 3], "0.918"),
                  ("atrial fibrillation", [12, 14, 11, 13], "0.385"), ("chronic kidney disease", [3, 3, 4, 1], "0.490"),
                  ("coronary artery disease", [2, 1, 2, 5], "0.337")]:
    ynk(lab, y, p=p)
tab("NYHA class II / III", [[11, 14, 14, 15], [2, 0, 0, 0]], "0.051", orient="rows: NYHA II / III; columns: 4 arms")
for lab, y, p in [("ARNI", [1, 1, 1, 1], "> 0.999"), ("ACE inhibitor", [0, 1, 0, 0], "0.732"), ("ARB", [5, 4, 6, 10], "0.222"),
                  ("beta-blocker", [8, 7, 6, 9], "0.762"), ("diuretic", [12, 8, 9, 10], "0.194"), ("aldosterone antagonist", [3, 3, 2, 1], "0.609")]:
    ynk(lab, y, p=p)

# ---------------------------------------------------------------- 90
paper(90, "medicine (critical care, septic shock and stroke)", "counts")
ctx(software="R", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Categorical variables are described as percentages, and intergroup comparisons were conducted via the chi-square test.",
    loc="methods", groups=("stroke", "control"), n=(608, 1519), src="table 1")
yn("male", 358, 890, "0.90", statistic="χ2=0.02")
yn("hypertension", 432, 564, "<0.01", statistic="χ2=200.68")
yn("smoking", 178, 442, "0.93", statistic="χ2=0.01")

# ---------------------------------------------------------------- 91
paper(91, "psychology (deception detection, eye tracking)", "not_counts", 0, 0,
      note="Mann-Whitney on eye-tracking features (durations, numbers of fixations per trial without per-level counts)")

# ---------------------------------------------------------------- 92
paper(92, "medicine (critical care, renal replacement therapy)", "counts")
ctx(software="SPSS 17.0", test="Pearson chi-square test", method="asymptotic", stat="chisq",
    quote="Categorical variables were compared using the Pearson chi-square test, while Fisher’s exact test was used when expected cell counts were small. | Continuous variables were compared using the independent-samples t-test, and categorical variables were compared using the Pearson chi-square test.",
    loc="methods|table header", groups=("SLED", "oXiris CRRT"), n=(30, 30), src="table 1")
tab("sex female / male", [[11, 19], [8, 22]], "0.405", statistic="χ² = 0.69")
for lab, a, b, st, p in [("diabetes mellitus", 16, 22, "2.58", "0.108"), ("hypertension", 15, 15, "0.00", "1"),
                         ("ischemic heart disease", 14, 17, "0.60", "0.438"), ("chronic liver disease", 10, 7, "0.74", "0.39"),
                         ("COPD", 5, 6, "0.11", "0.739")]:
    yn(lab, a, b, p, statistic=f"χ² = {st}")
yn(">=3 vasopressors at baseline", 6, 24, "< 0.001", statistic="χ² = 21.60", src="table 2")
yn("vasopressor-free at 72 hours (evaluable patients)", 12, 4, "0.084", n=(25, 18), statistic="χ² = 2.98", src="table 3")
yn("invasive mechanical ventilation at baseline", 19, 27, "0.015", statistic="χ² = 5.96", src="table 3")
yn("ICU mortality", 15, 25, "0.006", statistic="χ² = 7.50", src="table 5")
yn("dialysis independence at hospital discharge", 12, 3, "0.007", statistic="χ² = 7.20", src="table 5")
ctx(test="Fisher exact test", method="exact", stat="prob",
    quote="Categorical comparisons were performed using the two-sided Fisher’s exact test because of small expected cell counts.",
    loc="table header", src="table 6")
for lab, a, b, p in [("community-acquired pneumonia", 8, 12, "0.412"), ("ventilator-associated pneumonia", 2, 2, "1"),
                     ("urinary tract infection", 6, 5, "1"), ("spontaneous bacterial peritonitis", 3, 3, "1"),
                     ("lower-limb cellulitis", 4, 1, "0.353"), ("perianal abscess", 2, 1, "1"),
                     ("abdominal sepsis or intestinal obstruction", 1, 2, "1"), ("disseminated tuberculosis", 1, 0, "1")]:
    yn(f"infection source {lab}", a, b, p)

# ---------------------------------------------------------------- 93
paper(93, "biology (motor control, network simulation)", "not_counts", 0, 0,
      note="KS goodness-of-fit of a power-law exponent on simulated network degrees; no counts printed")

# ---------------------------------------------------------------- 94
paper(94, "medicine (cardiology, TAVI)", "not_counts", 0, 0,
      note="chi-square / Fisher named in methods; no group comparison of counts reported in the main text (regression on aortic angulation; group data in supplement)")

# ---------------------------------------------------------------- 95
paper(95, "public health (smoking cessation trial protocol)", "not_research", 0, 0, note="trial protocol, no results")

# ---------------------------------------------------------------- 96
import importlib.util as _iu
_s = _iu.spec_from_file_location("b96", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "work", "b96.py")); b96 = _iu.module_from_spec(_s); _s.loader.exec_module(b96)
paper(96, "medicine (gastroenterology, H. pylori eradication)", "counts", n_tests=52,
      note="Table 1 unweighted P recorded (IPW-P not, weighted); Table 3 eradication by factor within regimen: eradicated counts from Table 3, level sizes from Table 1 (percentages agree to 0.1); 3 Table 3 tests not recorded because the percentages do not fit the Table 1 sizes (income EBAL 171 (85.9) of 196; smoking EBAF 101 (87.1) / 18 (90.0) of 117 / 21; shared tableware EBAT 59 (84.7) of 59); Table 4 single adverse events have no test")
ctx(software="SPSS 23.0", test="Chi-square test or Fisher test (not stated which)", method="unspecified", stat="chisq",
    quote="The chi-square test or Fisher’s test was used", loc="methods", groups=("EBAC", "EBAL", "EBAF", "EBAT"), src="table 1")
for f, (levels, ns) in b96.T1.items():
    p = {"gender": "< 0.001", "education": "< 0.001", "monthly income": "< 0.001", "living region": "0.018", "used amoxicillin": "0.048",
         "smoking": "< 0.001", "alcohol": "0.002", "shared tableware": "< 0.001", "shared water cup": "< 0.001"}[f]
    tab(f"{f} {levels[0]} / {levels[1]} by regimen", [[x[0] for x in ns], [x[1] for x in ns]], p,
        orient=f"rows: {levels[0]} / {levels[1]}; columns: EBAC / EBAL / EBAF / EBAT")
ctx(src="table 2")
ynk("eradication ITT", [204, 202, 126, 136], n=(271, 268, 152, 183), p="0.186")
ynk("eradication PP", [204, 202, 126, 136], n=(245, 238, 138, 165), p="0.086")
skip = {("monthly income", "EBAL"), ("smoking", "EBAF"), ("shared tableware", "EBAT")}
for f, (levels, ns) in b96.T1.items():
    ps, vals = b96.T3[f]
    for reg, n, (a, pa, b, pb), p in zip(b96.REG, ns, vals, ps):
        if (f, reg) in skip:
            continue
        ctx(groups=levels)
        yn(f"eradication (PP) by {f}, {reg} group", a, b, p, n=n, src="table 3 (level sizes from table 1)",
           notes="columns: eradicated / not eradicated")
ctx(groups=("EBAC", "EBAL", "EBAF", "EBAT"), src="table 4")
N4 = (271, 268, 152, 183)
ynk("any adverse event", [34, 20, 33, 49], n=N4, p="< 0.001")
ynk("mild adverse event", [26, 18, 20, 30], n=N4, p="0.007")
ynk("moderate adverse event", [8, 2, 13, 19], n=N4, p="< 0.001")
ynk("compliance", [267, 256, 148, 178], n=N4, p="0.219")

# ---------------------------------------------------------------- 97
paper(97, "medicine (obstetrics, gestational diabetes)", "counts")
ctx(software="SPSS 26.0", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Comparisons of baseline characteristics between the GDM and non-GDM groups were performed using the Student’s t-test or Mann–Whitney U-test for continuous variables, as appropriate, and the chi-square test for categorical variables.",
    loc="methods", groups=("non-GDM", "GDM"), n=(204, 98), src="table 1")
yn("family history of DM", 23, 23, "0.006")
yn("chronic hypertension", 2, 3, "0.185")
yn("dyslipidemia", 0, 4, "0.004")
tab("parity nulliparous / parous", [[129, 75], [61, 37]], "0.868")

# ---------------------------------------------------------------- 98
paper(98, "medicine (urology, antibiotic prophylaxis)", "counts",
      note="statistics printed with the mathematical italic chi sign (𝜒2), written here as χ2; several statistics do not fit the counts (male 1641/2083 vs 588/831, χ2 = 3.06); symptomatic UTI fosfomycin 48 (8.2%) does not fit n = 831 (5.8%); injection ADR fosfomycin printed 'Not applicable' (oral drug), read as 0")
ctx(software="not stated", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Comparisons between groups were performed using the chi-square test or Fisher’s exact test for categorical variables and the independent Student’s t-test for continuous variables.",
    loc="methods|table header", groups=("amikacin", "fosfomycin"), n=(2083, 831), src="table 1")
for lab, a, b, st, p in [("male sex", 1641, 588, "3.06", "0.08"), ("diabetes mellitus", 214, 97, "0.98", "0.32"),
                         ("per-urethral catheter present", 88, 39, "0.30", "0.58"), ("prior UTI", 231, 112, "2.88", "0.09")]:
    yn(lab, a, b, p, statistic=f"χ2 = {st}")
ctx(src="table 2")
ctx(test="Chi-square test with Yates correction")
yn("symptomatic UTI", 139, 48, "0.42", statistic="χ2 (Yates) = 0.65", notes="48 (8.2%) printed; 48/831 = 5.8%")
yn("culture-positive UTI", 44, 17, "0.91", statistic="χ2 (Yates) = 0.0")
ctx(test="Fisher exact test", method="exact", stat="prob")
yn("acute kidney injury", 54, 1, "<0.001")
ctx(test="Chi-square test", method="asymptotic", stat="chisq")
yn("gastrointestinal ADRs", 49, 69, "<0.001", statistic="χ2 = 52.62")
raw("Fisher exact test, injection-related ADRs amikacin vs fosfomycin (2x2)", [[40, 2043], [0, 831]], "<0.001",
    family="contingency_2xk", method="exact", stat="prob",
    ds="rebuilt (table 2): fosfomycin printed 'Not applicable', read as 0 of 831", recon="oral fosfomycin has no injection; 0 events assumed",
    notes="rows: amikacin (n=2083) / fosfomycin (n=831); columns: yes / no")

# ---------------------------------------------------------------- 99
paper(99, "medicine (critical care, delirium)", "counts")
ctx(software="SPSS 25.0", test="Chi-squared test", method="asymptotic", stat="chisq",
    quote="Between-group comparisons were performed using the Student’s t-test or Mann–Whitney U test for continuous variables, and the chi-squared test for categorical variables.",
    loc="methods", groups=("OBPM", "SOC"), n=(39, 80), src="table 1")
for lab, a, b, p in [("male", 28, 58, "1.000"), ("sepsis", 26, 56, "0.875"), ("mechanical ventilation", 31, 58, "0.549"),
                     ("use of glucocorticoid", 8, 18, "0.992"), ("use of vasoactive agents", 30, 35, "0.001")]:
    yn(lab, a, b, p)
ctx(src="table 4")
for lab, a, b, p in [("delirium", 13, 44, "0.043"), ("all-cause mortality", 12, 15, "0.216"), ("multiple organ failure", 7, 9, "0.392"),
                     ("refractory septic shock", 4, 3, "0.215"), ("refractory respiratory failure", 1, 2, "1.000"), ("cardiac arrest", 0, 1, "1.000")]:
    yn(lab, a, b, p)

# ---------------------------------------------------------------- 100
paper(100, "medicine (ophthalmic genetics, Bietti crystalline dystrophy)", "counts",
      note="the categorical comparisons are in supplementary tables 4-5 (not read); 3 tables rebuilt from the patient-level Tables 1-2 (LOF group from 'Number of LOF variants' >= 1, ORT presence from the ORT column); this coding is an interpretation")
ctx(software="SPSS 21.0", test="Pearson chi-square or Fisher exact test (not stated which)", method="unspecified", stat="chisq",
    quote="Pearson chi-square and Fisher exact tests were used to compare categorical values, and Mann-Whitney U test was used to compare continuous values.",
    loc="methods")
raw("Pearson chi-square or Fisher exact test (not stated which), disease stage 1 / 2 / 3, patients with >= 1 LOF variant (n=15) vs no LOF variant (n=17) (2x3)",
    [[2, 6, 7], [2, 6, 9]], "> 0.05", family="contingency_2xk",
    ds="rebuilt from patient-level Tables 1-2", recon="stage per patient from Table 1, LOF count from Table 2",
    notes="rows: >= 1 LOF (n=15) / no LOF (n=17); columns: stage 1 / 2 / 3; text: no significant differences (p > 0.05, Supplementary Table 4)")
raw("Pearson chi-square or Fisher exact test (not stated which), outer retinal tubulation present / absent, >= 1 LOF variant (n=15) vs no LOF (n=17) (2x2)",
    [[7, 8], [6, 11]], "> 0.05", family="contingency_2xk",
    ds="rebuilt from patient-level Tables 1-2", recon="ORT column of Table 1 (OU = present, N = absent), LOF count from Table 2",
    notes="rows: >= 1 LOF / no LOF; columns: ORT present / absent")
raw("Pearson chi-square or Fisher exact test (not stated which), disease stage 1 / 2 / 3, homozygous c.802-8_810del17insGC (n=6) vs other genotypes (n=26) (2x3)",
    [[2, 1, 3], [2, 11, 13]], "> 0.05", family="contingency_2xk",
    ds="rebuilt from patient-level Tables 1-2", recon="patients P17-P22 carry the variant",
    notes="rows: variant / other genotypes; columns: stage 1 / 2 / 3; text: p > 0.05, Supplementary Table 5")

# ---------------------------------------------------------------- 101
paper(101, "neuroscience (fMRI reliability, deep brain stimulation)", "not_counts", 0, 0, note="Wilcoxon tests and correlations on ICC values (continuous)")

# ---------------------------------------------------------------- 102
paper(102, "medicine (haematology, AI sickle cell)", "not_counts", 0, 0,
      note="Table 4 footnote labels the p-values 'chi-square' but the compared values are means of CBC parameters (continuous); no test on counts")

# ---------------------------------------------------------------- 103
paper(103, "public health (cohort, psychological frailty)", "counts",
      note="Table 1 by PFI tertile; level counts sum to 4060 for variables with stated missing data (footnote), so missing values look imputed; counts copied as printed")
ctx(software="R 4.2.2 and Free Statistics 2.3", test="Chi-squared test", method="asymptotic", stat="chisq",
    quote="Between-group comparisons were performed using chi-squared tests for categorical variables and t-tests or Wilcoxon rank-sum tests for continuous variables.",
    loc="methods", groups=("T1", "T2", "T3"), src="table 1")
for lab, c, p in [("gender female / male", [[332, 605, 849], [807, 948, 519]], "< 0.001"),
                  ("residence rural / urban", [[764, 1220, 1215], [375, 333, 153]], "< 0.001"),
                  ("education (4 levels)", [[314, 676, 942], [308, 409, 267], [318, 314, 118], [199, 154, 41]], "< 0.001"),
                  ("marital status married / other", [[968, 1277, 1038], [171, 276, 330]], "< 0.001"),
                  ("smoking no / yes", [[997, 1387, 1261], [142, 166, 107]], "< 0.001"),
                  ("drinking no / yes", [[582, 929, 990], [557, 624, 378]], "< 0.001"),
                  ("hypertension no / yes", [[1025, 1366, 1185], [114, 187, 183]], "0.034"),
                  ("dyslipidemia no / yes", [[1053, 1451, 1264], [86, 102, 104]], "0.479"),
                  ("lung disease no / yes", [[1096, 1488, 1291], [43, 65, 77]], "0.058"),
                  ("liver disease no / yes", [[1114, 1512, 1335], [25, 41, 33]], "0.758"),
                  ("kidney disease no / yes", [[1118, 1512, 1310], [21, 41, 58]], "0.001"),
                  ("diabetes no / yes", [[1100, 1505, 1296], [39, 48, 72]], "0.006"),
                  ("heart disease no / yes", [[1087, 1456, 1252], [52, 97, 116]], "< 0.001"),
                  ("stroke no / yes", [[1127, 1527, 1322], [12, 26, 46]], "< 0.001"),
                  ("CMD no / yes", [[1038, 1388, 1156], [101, 165, 212]], "< 0.001")]:
    tab(lab + " by PFI tertile", c, p, orient="rows: levels as printed; columns: T1 (n=1139) / T2 (n=1553) / T3 (n=1368)")

# ---------------------------------------------------------------- 104
paper(104, "pharmacology (pharmacovigilance, erythema multiforme)", "not_counts", 0, 0,
      note="log-rank tests and Kendall tau-b on time to onset; count tables (Tables 4-6) without a test")

# ---------------------------------------------------------------- 105
paper(105, "medicine (spine surgery, epidural abscess)", "counts")
ctx(software="SPSS 22.0", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Independent t-tests were used to compare continuous variables, and chi-square tests were used for categorical variables.",
    loc="methods", groups=("conservative", "surgery"), n=(24, 101), src="table 1")
tab("gender male / female", [[12, 12], [61, 40]], "0.35")
yn("cord T2 hyperintensity", 8, 36, "0.831")
yn("ossification of the ligamentum flavum", 3, 23, "0.265")
yn(">50% contrast enhancement on MRI", 7, 42, "0.263")

# ---------------------------------------------------------------- 106
paper(106, "medicine (spine surgery, 3D-printed templates)", "counts",
      note="categorical p-values without a named test (methods name Wilcoxon signed-rank and Mann-Whitney only); sex p = 0.835 fits the uncorrected Pearson chi-square; Table 3 screw grades without a test")
ctx(software="SPSS 29.0", test="test not named (methods name only Wilcoxon signed-rank and Mann-Whitney U)", method="unspecified", stat="chisq",
    quote="none", groups=("3D-printed template", "free-hand"), n=(10, 11), src="table 1")
tab("sex male / female", [[5, 5], [6, 5]], "0.835")
tab("etiology (4 levels)", [[4, 4, 1, 1], [4, 6, 1, 0]], "0.716")
yn("comorbidity", 5, 5, "0.835")
tab("presenting symptom neck pain / weakness / paresthesia", [[5, 3, 2], [7, 2, 2]], "0.784")
tab("Nurick grade 0 / 1", [[6, 4], [6, 5]], "0.806", src="table 4")
tab("neck stiffness none / mild / severe", [[6, 3, 1], [7, 4, 0]], "0.741", src="table 4")

# ---------------------------------------------------------------- 107
paper(107, "neuroscience (dementia with Lewy bodies, MRI)", "counts", note="Table 1 sex test; p is FDR-corrected (pFDR)")
ctx(software="Python 3.11 and R 4.5.0", test="Chi-squared test", method="asymptotic", stat="chisq",
    quote="Differences in sex were assessed using a chi-square test. | Cohort differences are assessed using chi-squared test for dichotomous variables.",
    loc="methods|table footnote", groups=("DLB", "OA"), src="table 1")
tab("sex female / male", [[11, 28], [17, 13]], "0.06", statistic="3.4", notes="printed '3.4 (0.06)' in column 'Cohort differences (pFDR)'; p is FDR-corrected")

# ---------------------------------------------------------------- 108
paper(108, "medicine (radiology, uterine leiomyoma)", "counts", note="Table 5: each ultrasound method cross-tabulated with MRI on the same 41 fibroids (agreement data tested as association)")
ctx(software="SPSS 29", test="Chi-square test (crosstabulation)", method="asymptotic", stat="chisq",
    quote="Crosstabulation analysis with chi-square testing was performed to compare categorical variables between imaging modalities.",
    loc="methods", src="table 5")
tab("degenerative changes on standard US (no / yes) vs on MRI (no / yes)", [[5, 7], [17, 12]], "0.322",
    orient="rows: US no / yes; columns: MRI no / yes")
tab("degenerative changes on Fiji ImageJ-US (no / yes) vs on MRI (no / yes)", [[18, 3], [4, 16]], "<0.001",
    orient="rows: ImageJ-US no / yes; columns: MRI no / yes")

# ---------------------------------------------------------------- 109
paper(109, "psychology (older adults, loneliness)", "no_counts", 4, 0,
      note="chi-square tests men vs women on social isolation, loneliness, depression and concern; only overall percentages printed, no counts by sex; the printed 'x2 = 0.825' values look like p-values; sizes rows only for the two binary outcomes (category numbers of SI and L not stated)")
ctx(software="Jamovi 2.7", method="asymptotic",
    quote="For categorical variables, Chi-square tests were used to compare proportions between groups.", loc="methods")
sizes("Chi-square test, GDS-15 depression indicators (yes / no), men (n=48) vs women (n=102) (2x2); printed x2 = 0.470", 2, 2, 150)
sizes("Chi-square test, high pandemic-related concern (>5) yes / no, men (n=48) vs women (n=102) (2x2); printed x2 = 0.127", 2, 2, 150)

# ---------------------------------------------------------------- 110
paper(110, "biology (mouse model, cardiac MRI)", "not_counts", 0, 0, note="Mann-Whitney / Kruskal-Wallis on continuous measurements in mice")

# ---------------------------------------------------------------- 111
paper(111, "psychiatry (autism and first-episode psychosis)", "counts",
      note="Table 3 sex p printed '< 1.00'; Table 4 Fisher rows print a 'FET =' statistic; antipsychotic use rows (12 of 11 patients) not tested")
ctx(software="SPSS 29.0", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Demographic and clinical characteristics of all participants were compared using Chi‐square tests (or Fisher's Exact Test, FET, when assumptions were violated) for categorical variables.",
    loc="methods", groups=("FEP-ASD", "FEP-O", "ASD", "TD"), src="table 3")
tab("sex male / female by 4 groups", [[5, 5, 5, 6], [6, 6, 6, 6]], "< 1.00", statistic="χ2 = 0.073", sig="false",
    orient="rows: male / female; columns: FEP-ASD / FEP-O / ASD / TD")
ctx(groups=("FEP-ASD", "FEP-O"), src="table 4")
tab("affective / non-affective psychosis", [[4, 7], [7, 4]], "0.20", statistic="χ2 = 1.63")
tab("antidepressant use yes / no", [[5, 6], [5, 6]], "> 0.99", statistic="χ2 < 0.001")
ctx(test="Fisher exact test", method="exact", stat="prob")
tab("olanzapine or clozapine / other atypical antipsychotic", [[3, 8], [1, 10]], "0.58", statistic="FET = 1.27")
tab("mood stabilizer use yes / no", [[5, 6], [1, 10]], "0.15", statistic="FET = 3.92")
tab("benzodiazepine use yes / no", [[1, 10], [2, 9]], "> 0.99", statistic="FET = 0.39")
tab("benzhexol use yes / no", [[2, 9], [4, 7]], "0.64", statistic="FET = 0.93")

# ---------------------------------------------------------------- 112
paper(112, "medicine (bariatric surgery, questionnaire validation)", "not_counts", 0, 0, note="chi-square named in methods; no result of a test on counts reported")

# ---------------------------------------------------------------- 113
paper(113, "sports medicine (visually impaired athletes)", "counts", note="one Fisher test in the text; poor-sleeper percentages by subgroup without a test result")
ctx(software="SPSS 28.0", test="Fisher exact test", method="exact", stat="prob",
    quote="among BXC-only athletes, 21 had congenital and 12 acquired visual impairment, while among multisport athletes, 12 had congenital and 8 acquired impairment (Fisher’s exact p = 1.00)",
    loc="methods", groups=("BXC-only", "multisport"), src="methods text")
tab("visual impairment onset congenital / acquired", [[21, 12], [12, 8]], "1.00")

# ---------------------------------------------------------------- 114
paper(114, "medicine (nephrology, haemodialysis sleep)", "counts")
ctx(software="R 4.2.2", test=AS, method="unspecified", stat="chisq",
    quote="Between-group comparisons were performed using the independent samples t-test, Mann–Whitney U test, χ2 test, or Fisher’s exact test, as appropriate",
    loc="table footnote", groups=("normal", "sleep disorder"), n=(64, 144), src="table 1")
for lab, c, st, p in [("sex female / male", [[23, 41], [53, 91]], "0.01", "0.904"),
                      ("vascular access AVF no / yes", [[7, 57], [28, 116]], "2.29", "0.130"),
                      ("sessions per week 1 / 2 / 3", [[4, 4, 56], [4, 17, 123]], "2.77", "0.251"),
                      ("education <=9 / >9 years", [[44, 20], [91, 53]], "0.60", "0.438"),
                      ("married no / yes", [[8, 56], [7, 137]], "2.81", "0.094"),
                      ("income > expenditure no / yes", [[23, 41], [43, 101]], "0.76", "0.385"),
                      ("primary cause CGN / H-CKD / DKD / other", [[45, 6, 8, 5], [77, 10, 34, 23]], "7.38", "0.061"),
                      ("diabetes no / yes", [[50, 14], [98, 46]], "2.19", "0.139"),
                      ("hypertension no / yes", [[7, 57], [15, 129]], "0.01", "0.910"),
                      ("cerebrovascular disease no / yes", [[58, 6], [133, 11]], "0.18", "0.673"),
                      ("cardiovascular disease no / yes", [[56, 8], [133, 11]], "1.26", "0.261"),
                      ("restless legs syndrome no / yes", [[45, 19], [53, 91]], "19.96", "< .001")]:
    tab(lab, c, p, statistic=f"χ2 = {st}", notes="statistic printed in the column 't/Z/χ2'")

# ---------------------------------------------------------------- 115
paper(115, "medical education (haematology teaching)", "counts",
      note="Table 2: methods say Mann-Whitney U for the ranked satisfaction data, but the table prints 'χ2 value' and 8.751 / 6.657 equal the Pearson chi-square of the 2x3 tables; recorded as chi-square. Several printed χ2 do not fit the counts (learning motivation 7.273, counts give 4.60; clinical thinking 6.977, counts give 1.67; clinical thinking percentages do not fit n = 30)")
ctx(software="GraphPad Prism 8.0", test="Chi-square test (table header 'χ2 value'; methods name Mann-Whitney U)", method="asymptotic", stat="chisq",
    quote="χ2 value | For the teaching satisfaction data, which are ranked, the Mann–Whitney U test was employed.",
    loc="table header|methods", groups=("control", "experimental"), src="table 2")
for lab, a, b, st, p in [("teaching mode", [15, 8, 7], [23, 7, 0], "8.751", "0.013"),
                         ("learning motivation", [20, 7, 3], [26, 4, 0], "7.273", "0.026"),
                         ("independent learning ability", [12, 5, 13], [18, 8, 4], "6.657", "0.036"),
                         ("clinical thinking ability", [17, 5, 8], [20, 6, 4], "6.977", "0.031"),
                         ("mastery of theoretical knowledge", [19, 5, 6], [24, 4, 2], "7.079", "0.029"),
                         ("proficiency in operational skills", [12, 5, 13], [20, 6, 4], "6.856", "0.032"),
                         ("analytical and problem-solving abilities", [11, 7, 12], [19, 8, 3], "7.600", "0.022"),
                         ("overall teaching satisfaction", [11, 9, 10], [21, 7, 2], "8.708", "0.013")]:
    tab(f"satisfaction very satisfied / satisfied / dissatisfied, {lab}", [a, b], p, statistic=f"χ2 = {st}")

# ---------------------------------------------------------------- 116
paper(116, "health services research (vignette survey, consultation time)", "no_counts", 7, 0,
      note="chi-square balance tests of characteristics across the 4 vignette groups are in Supplementary Table 1 (not in the main text); sizes rows use the levels of Table 1 and 4 groups; Likert comparisons (Mann-Whitney in supplement) have no per-level counts and the group sizes are not stated")
ctx(software="Stata 17.0", method="asymptotic",
    quote="Homogeneity of baseline characteristics across the four consultation time groups within each sample was assessed using chi-square tests for categorical variables and one-way analysis of variance (ANOVA) for continuous variables.",
    loc="methods")
for lab, r, n in [("gender, general public", 2, 2023), ("marital status, general public", 2, 2023), ("region SMA / non-SMA, general public", 2, 2023),
                  ("household income (5 levels), general public", 5, 2023), ("gender (3 levels), physicians", 3, 324),
                  ("marital status, physicians", 2, 324), ("region, physicians", 2, 324)]:
    sizes(f"Chi-square test, {lab}, across 4 consultation time groups", 4, r, n,
          family="contingency_2xk" if r == 2 else "contingency_rxc", notes="results in Supplementary Table 1 (not read)")

# ---------------------------------------------------------------- 117
paper(117, "neuroscience (brain development, connectivity)", "not_counts", 0, 0, note="Wilcoxon rank-sum on connectivity and volumes (continuous)")

# ---------------------------------------------------------------- 118
paper(118, "biomedical engineering (CSF flow MRI)", "not_counts", 0, 0, note="Mann-Whitney on continuous parameters; sex counts without a test")

# ---------------------------------------------------------------- 119
paper(119, "medicine (vascular surgery after arthroplasty)", "counts", note="one Fisher test in the discussion text")
ctx(software="not stated", test="Fisher exact test", method="exact", stat="prob",
    quote="Although the small subgroup sizes preclude formal statistical comparison (Fisher’s exact test, p = 0.49 for endovascular vs. open)",
    loc="results text", groups=("endovascular", "open"), src="discussion text")
yn("primary 30-day patency, endovascular (7/7) vs open (8/10)", 7, 8, "0.49", n=(7, 10))

# ---------------------------------------------------------------- 120
paper(120, "medicine (lung cancer immunotherapy)", "counts", note="response row defines the groups (responders = CR/PR/SD), tested anyway")
ctx(software="GraphPad Prism 10.0 and SPSS 27.0", test="Fisher exact test", method="exact", stat="prob",
    quote="We used Fisher’s exact test to assess associations between categorical variables, given our small sample size.",
    loc="methods", groups=("responders", "non-responders"), n=(17, 8), src="table 1")
tab("sex male / female", [[13, 4], [7, 1]], ">0.9999")
tab("histology squamous / adenocarcinoma", [[13, 4], [5, 3]], "0.6396")
tab("stage III / IV", [[8, 9], [3, 5]], ">0.9999")
tab("response CR / PR / SD / PD", [[3, 12, 2, 0], [0, 0, 0, 8]], "<0.0001")

# ---------------------------------------------------------------- 121
paper(121, "immunology (coronary artery disease, T cells)", "not_counts", 0, 0, note="Wilcoxon / Mann-Whitney / Kruskal-Wallis on cell frequencies (continuous)")

# ---------------------------------------------------------------- 122
paper(122, "geriatrics (preventive care RCT, long-term follow-up)", "counts")
ctx(software="STATA 12 and SPSS 22", test="Pearson chi-square test", method="asymptotic", stat="chisq",
    quote="T-Tests were used to analyse age, and Pearson's Chi Square Tests for all other variables.",
    loc="methods", groups=("intervention", "control"), src="table 1")
yn("female, 1-year follow-up", 356, 850, "0.84", n=(581, 1376))
yn("fair/poor self-perceived health, 1-year follow-up", 141, 399, "0.03", n=(574, 1352))
tab("LUCAS FA index robust / transient / frail, 1-year follow-up", [[391, 120, 69], [861, 304, 203]], "0.12")
yn("female, 12-year follow-up", 198, 395, "0.76", n=(320, 628))
yn("fair/poor self-perceived health, 12-year follow-up", 124, 252, "0.60", n=(316, 614))
yn("need of nursing care, 12-year follow-up", 21, 62, "0.09", n=(320, 628))
tab("LUCAS FA index robust / transient / frail, 12-year follow-up", [[160, 61, 99], [307, 107, 214]], "0.56")

# ---------------------------------------------------------------- 123
paper(123, "physiology (patellofemoral pain, TMS)", "not_counts", 0, 0, note="t-tests / Mann-Whitney on continuous measures; sex counts without a test")

# ---------------------------------------------------------------- 124
paper(124, "medical ethics (survey of urologists)", "counts",
      note="Tables 5-8: answers (rows) by participant characteristic (columns); rows marked 'χ² (p (MC %95))' use the Fisher-Freeman-Halton exact test with a Monte Carlo p (footnote), the others Pearson chi-square; decimal commas in the paper written as dots in reported_p; Table 7 Q12 by region repeats the Table 6 Q4 by region counts with another χ²; Table 8 last two tests print the same χ² and p")
YRS = "1-5 / 6-10 / 11-15 / 16-20 / 21-25 / >25 y"; INST = "state / training and research / city / university / private hospital / private clinic"
TIT = "specialist / assistant prof / associate prof / professor"; UG = "undergraduate ethics education yes / no / do not remember"
PG = "postgraduate ethics education yes / no / do not remember"; REG = "7 regions"; AGR = "agree / disagree / no opinion"
T124 = [
 ("table 5", "knowledge Q1 yes / no", YRS, [[4, 3, 13, 4, 6, 17], [8, 17, 8, 11, 11, 19]], "χ² = 11,732", "0.039", False),
 ("table 5", "knowledge Q1 yes / no", INST, [[10, 8, 1, 17, 8, 3], [15, 25, 6, 15, 4, 9]], "χ² = 11,874", "0.034", True),
 ("table 5", "knowledge Q1 yes / no", UG, [[38, 9, 0], [52, 13, 9]], "χ² = 6,790", "0.034", True),
 ("table 5", "knowledge Q2 yes / no", YRS, [[1, 3, 8, 2, 3, 16], [11, 17, 13, 13, 14, 20]], "χ² = 11,554", "0.037", True),
 ("table 5", "knowledge Q3 yes / no / do not remember", "married / divorced / single", [[11, 1, 0], [30, 4, 4], [68, 3, 0]], "χ² = 9,552", "0.024", True),
 ("table 5", "knowledge Q4 yes / no / do not remember", TIT, [[5, 0, 7, 1], [42, 12, 16, 12], [18, 0, 3, 5]], "χ² = 13,499", "0.021", True),
 ("table 5", "knowledge Q4 yes / no / do not remember", PG, [[1, 11, 1], [19, 54, 9], [3, 13, 10]], "χ² = 11,874", "0.034", True),
 ("table 5", "knowledge Q5 therapeutic / punitive / no opinion", TIT, [[17, 6, 9, 13], [43, 6, 15, 5], [5, 0, 2, 0]], "χ² = 13,150", "0.022", True),
 ("table 5", "knowledge Q6 punishment / treatment / both", TIT, [[29, 4, 9, 2], [8, 5, 6, 3], [28, 3, 11, 13]], "χ² = 13,744", "0.032", True),
 ("table 6", "attitude Q4 " + AGR, REG, [[13, 10, 3, 7, 7, 0, 0], [24, 5, 7, 26, 5, 5, 1], [4, 0, 1, 1, 0, 1, 1]], "χ² = 22,374", "0.010", True),
 ("table 6", "attitude Q4 " + AGR, UG, [[30, 9, 1], [55, 13, 5], [5, 0, 3]], "χ² = 8,711", "0.043", True),
 ("table 6", "attitude Q7 should / should not / no opinion", TIT, [[51, 6, 22, 17], [11, 6, 4, 0], [3, 0, 0, 1]], "χ² = 12,526", "0.024", True),
 ("table 6", "attitude Q8 yes / no / no opinion", REG, [[15, 8, 3, 5, 8, 3, 0], [22, 7, 4, 27, 4, 3, 1], [4, 0, 4, 2, 0, 0, 1]], "χ² = 25,763", "0.002", True),
 ("table 6", "attitude Q9 yes / no / no opinion", UG, [[62, 16, 4], [22, 2, 2], [6, 4, 3]], "χ² = 9,013", "0.039", True),
 ("table 7", "proposition Q3 " + AGR, TIT, [[4, 3, 5, 2], [50, 9, 21, 11], [11, 0, 0, 5]], "χ² = 14.337", "0.013", True),
 ("table 7", "proposition Q6 " + AGR, UG, [[59, 8, 2], [20, 9, 4], [11, 5, 3]], "χ² = 11.189", "0.025", False),
 ("table 7", "proposition Q7 " + AGR, UG, [[48, 6, 1], [28, 11, 2], [14, 5, 6]], "χ² = 17.817", "0.004", False),
 ("table 7", "proposition Q8 " + AGR, "has children yes / no", [[45, 11], [33, 11], [21, 0]], "χ² = 6.122", "0.040", False),
 ("table 7", "proposition Q9 " + AGR, TIT, [[22, 0, 8, 4], [34, 11, 18, 9], [9, 1, 0, 5]], "χ² = 15.150", "0.012", True),
 ("table 7", "proposition Q10 " + AGR, TIT, [[28, 10, 19, 6], [28, 1, 6, 9], [9, 1, 1, 3]], "χ² = 14.174", "0.020", True),
 ("table 7", "proposition Q10 " + AGR, PG, [[12, 44, 7], [10, 28, 6], [1, 6, 7]], "χ² = 13.489a", "0.009", False),
 ("table 7", "proposition Q11 " + AGR, "7 urology subspecialties", [[19, 37, 13, 4, 3, 5, 5], [4, 10, 1, 3, 1, 0, 0], [6, 1, 3, 1, 3, 0, 2]], "χ² = 19.917", "0.023", True),
 ("table 7", "proposition Q12 " + AGR, YRS, [[4, 5, 4, 0, 8, 9], [7, 9, 16, 11, 4, 23], [1, 6, 1, 4, 5, 4]], "χ² = 22.104", "0.009", True),
 ("table 7", "proposition Q12 " + AGR, REG, [[13, 10, 3, 7, 7, 0, 0], [24, 5, 7, 26, 5, 5, 1], [4, 0, 1, 1, 0, 1, 1]], "χ² = 25.406", "0.005", True),
 ("table 7", "proposition Q13 " + AGR, TIT, [[26, 10, 17, 8], [23, 1, 7, 3], [16, 1, 2, 7]], "χ² = 14.083", "0.025", True),
 ("table 7", "proposition Q13 " + AGR, REG, [[17, 7, 2, 23, 6, 5, 1], [14, 8, 1, 7, 3, 0, 1], [10, 0, 8, 4, 3, 1, 0]], "χ² = 28.335", "0.002", True),
 ("table 7", "proposition Q14 " + AGR, "age <30 / 30-40 / 41-50 / 51-60 / >61", [[3, 20, 27, 8, 5], [3, 12, 6, 4, 7], [1, 6, 5, 9, 5]], "χ² = 16.693a", "0.033", False),
 ("table 7", "proposition Q16 " + AGR, REG, [[17, 6, 1, 8, 5, 0, 0], [22, 9, 7, 23, 5, 3, 2], [2, 0, 3, 3, 2, 3, 0]], "χ² = 19.924", "0.033", True),
 ("table 7", "proposition Q18 " + AGR, YRS, [[8, 16, 10, 12, 9, 32], [2, 3, 7, 2, 4, 3], [2, 1, 4, 1, 4, 1]], "χ² = 16.697", "0.044", True),
 ("table 7", "proposition Q18 " + AGR, PG, [[16, 61, 10], [6, 11, 4], [1, 6, 6]], "χ² = 11.804a", "0.019", False),
 ("table 7", "proposition Q21 " + AGR, INST, [[17, 16, 4, 21, 7, 6], [7, 4, 1, 5, 4, 5], [1, 13, 2, 6, 1, 1]], "χ² = 17.191", "0.044", True),
 ("table 8", "knowledge Q1 yes / no", "attitude Q9 yes / no / no opinion", [[26, 16, 5], [56, 10, 8]], "χ² = 7,396", "0.025", False),
 ("table 8", "knowledge Q2 yes / no", "attitude Q1 " + AGR, [[19, 12, 2], [68, 12, 8]], "χ² = 7,812", "0.027", False),
 ("table 8", "knowledge Q3 yes / no / do not remember", "attitude Q2 " + AGR, [[3, 5, 4], [11, 24, 3], [10, 55, 6]], "χ² = 10,172", "0.026", True),
 ("table 8", "knowledge Q6 punishment / treatment / both", "attitude Q1 " + AGR, [[23, 16, 5], [18, 2, 2], [46, 6, 3]], "χ² = 13,532", "0.005", True),
 ("table 8", "knowledge Q6 punishment / treatment / both", "attitude Q5 " + AGR, [[17, 19, 8], [18, 1, 3], [44, 7, 4]], "χ² = 13,532", "0.005", True),
]
for src, rows_lab, cols_lab, c, st, p, mc in T124:
    tname = "Fisher-Freeman-Halton exact test with Monte Carlo p (table: χ² (p (MC %95)))" if mc else "Pearson chi-square test"
    if mc:
        ctx(software="SPSS 26.0", test="Fisher-Freeman-Halton exact test with Monte Carlo p (table: χ² (p (MC %95)))", method="monte_carlo", stat="prob",
            quote="In cases where the expected cell frequencies were less than five, the Fisher–Freeman–Halton test and Monte Carlo simulation methods were applied, and the resulting p-values were reported. | As the assumptions of the Pearson Chi-square test were not met, the Fisher-Freeman-Halton exact test and Monte Carlo simulation p-value were used",
            loc="methods|table footnote")
    else:
        ctx(software="SPSS 26.0", test="Pearson chi-square test", method="asymptotic", stat="chisq",
            quote="Relationships between categorical variables were assessed using the Pearson Chi-square test.", loc="methods")
    tr = len(c) > 2 and all(len(x) == 2 for x in c)
    raw(f"{tname}, {rows_lab} by {cols_lab} ({len(c)}x{len(c[0])})", c, p, ds=f"{src}, exact", statistic=st,
        notes=(f"rows: {cols_lab}; columns: {rows_lab} (table transposed)" if tr else f"rows: {rows_lab}; columns: {cols_lab}"))

# ---------------------------------------------------------------- 125
paper(125, "medicine (oncology, prostate cancer trial)", "counts", note="Table 2, enzalutamide arm, by docetaxel use within IGF ratio strata")
ctx(software="R", test="Pearson chi-squared test", method="asymptotic", stat="chisq",
    quote="Pearson's Chi‐squared test.", loc="table footnote", groups=("no docetaxel", "docetaxel"), src="table 2")
tab("volume of disease low / high, high IGF1:IGFBP1 ratio", [[98, 52], [37, 93]], "< 0.001")
tab("timing of metastases metachronous / synchronous, high ratio", [[84, 66], [35, 95]], "< 0.001")
tab("volume of disease low / high, low IGF1:IGFBP1 ratio", [[39, 41], [21, 37]], "0.14")
tab("timing of metastases metachronous / synchronous, low ratio", [[32, 48], [18, 40]], "0.3")

# ---------------------------------------------------------------- 126
paper(126, "immunology (HIV vaccine phase 1 trials)", "no_counts", "~8", 0,
      note="two-sided Barnard tests of response rates between groups and McNemar tests over time; results only as figure marks with counts in supplementary tables S33, S57, S67-S69 (not read); group sizes per comparison not stated in the text, so no sizes rows")

# ---------------------------------------------------------------- 127
paper(127, "medicine (autism, gut microbiota)", "counts")
ctx(software="SPSS 26.0", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Categorical variables are presented as number (%) and were compared using the chi-square test.", loc="methods",
    groups=("ASD", "control"), n=(70, 70), src="table 1")
for lab, c, st, p in [("sex male / female", [[27, 43], [29, 41]], "0.03", "0.863"),
                      ("residence urban / rural", [[37, 33], [38, 32]], "0.00", "1.000"),
                      ("family income enough / enough and saving / not enough", [[25, 23, 22], [21, 28, 21]], "0.86", "0.650"),
                      ("father's education basic / primary-secondary / university", [[23, 30, 17], [28, 32, 10]], "2.37", "0.306"),
                      ("mother's education basic / primary-secondary / university", [[27, 32, 11], [28, 27, 15]], "1.06", "0.589"),
                      ("parental smoking yes / no", [[40, 30], [35, 35]], "0.46", "0.498"),
                      ("low birth weight yes / no", [[43, 27], [30, 40]], "4.12", "0.042"),
                      ("full-term delivery yes / no", [[38, 32], [47, 23]], "1.92", "0.166"),
                      ("NICU admission yes / no", [[37, 33], [38, 32]], "0.00", "1.000")]:
    tab(lab, c, p, statistic=f"χ2 = {st}")
ctx(src="table 3")
for lab, a, b, st, p in [("Prevotella detected", 38, 65, "24.83", "< 0.001"), ("Bifidobacterium detected", 32, 59, "21.22", "< 0.001"),
                         ("Lactobacillus detected", 30, 68, "46.56", "< 0.001"), ("Clostridium difficile detected", 51, 34, "7.67", "0.006"),
                         ("Bacteroidetes detected", 36, 26, "2.34", "0.126"), ("Firmicutes detected", 38, 53, "6.15", "0.013")]:
    yn(lab, a, b, p, statistic=f"χ2 = {st}")

# ---------------------------------------------------------------- 128
paper(128, "biology (macrophages, colitis)", "not_counts", 0, 0, note="Fisher test named for frequencies in methods; no applied test on counts identified in text or legends; t / Wilcoxon / ANOVA on continuous data")

# ---------------------------------------------------------------- 129
paper(129, "medicine (paediatric intensive care, ventilation physics)", "not_counts", 0, 0, note="KS only as normality test; formula agreement on continuous data")

# ---------------------------------------------------------------- 130
paper(130, "medicine (paediatric cardiology, hypoplastic left heart)", "counts",
      note="Table 1: 3 groups, row denominators from brackets; primary diagnosis test read as HLHS vs not HLHS (2x3), the subtype rows can also be part of the test (interpretation); Table 3: MH vs SH after excluding one centre")
ctx(software="StataIC 15", test="Pearson chi-square test", method="asymptotic", stat="chisq",
    quote="P values were calculated using Pearson’s 𝜒2 test for categorical variables and Kruskal–Wallis test for continuous variables.",
    loc="table footnote", groups=("MH", "SH", "SS1"), src="table 1")
N2420 = (276, 133, 2011)
ynk("sex male", [163, 80, 1219], n=N2420, p="0.95")
ynk("prenatal diagnosis", [233, 107, 1762], n=(275, 132, 2013), p="0.06")
ynk("primary diagnosis HLHS (vs not HLHS)", [192, 76, 1472], n=N2420, p="<0.001", notes="interpretation: HLHS vs not HLHS; subtypes of not-HLHS listed below in the table")
for lab, y, p in [("anomalous pulmonary venous return", [13, 5, 66], "0.469"), ("intact atrial septum", [21, 4, 40], "<0.001"),
                  ("intact or restrictive atrial septum", [71, 24, 245], "<0.001"), ("moderate or severe ventricular dysfunction", [15, 6, 32], "<0.001"),
                  ("moderate or severe AV valve regurgitation", [18, 9, 61], "0.002")]:
    ynk(lab, y, n=N2420, p=p)
ynk(">=1/12 preoperative risk factors", [197, 81, 765], n=(277, 133, 2013), p="<0.001")
ynk(">=4/12 preoperative risk factors", [64, 18, 73], n=(277, 133, 2013), p="<0.001")
ynk("major syndrome", [58, 30, 209], n=N2420, p="<0.001")
ynk("major noncardiac congenital anomaly", [46, 15, 125], n=N2420, p="<0.001")
ctx(quote="P values were calculated using Pearson’s 𝜒2 test for categorical variables and Wilcoxon rank‐sum test for continuous variables.",
    groups=("MH", "SH"), src="table 3")
yn("sex male", 163, 51, "0.69", n=(276, 90))
yn("prenatal diagnosis", 233, 71, "0.44", n=(275, 89))
yn("primary diagnosis HLHS", 192, 47, "0.001", n=(276, 90))
yn("major syndrome", 58, 27, "0.08", n=(276, 90))
yn("major noncardiac congenital anomaly", 46, 13, "0.62", n=(276, 90))

# ---------------------------------------------------------------- 131
paper(131, "medicine (tuberculosis, Ghana cohort)", "counts",
      note="Table 1 education: tertiary TB-DM printed 44 (6.8) in a row of 59 (4 fits), copied as printed; Table 3 lineage counts of TB-DM sum to 30, cohort n printed 29; L4 sub-lineage TB-only counts sum to 251, not 268 - 15 = 253; per-lineage and per-sub-lineage tests built as 'X vs other (classified) groups' with the others summed from the printed rows (footnote describes this for sub-lineages); nationality row has no p")
ctx(software="R 4.4.0", test="Pearson chi-square test", method="asymptotic", stat="chisq",
    quote="Significance calculated with Pearson’s χ².", loc="table footnote", groups=("TB-only", "TB-HIV", "TB-DM"), src="table 1")
for lab, c, p in [("gender male / female", [[448, 40, 49], [144, 23, 23]], "0.0557"),
                  ("age 15-25 / 26-40 / 41-70 / >70", [[109, 8, 2], [174, 29, 11], [284, 26, 56], [24, 0, 3]], "<0.0001"),
                  ("ethnicity (6 levels)", [[122, 16, 14], [234, 10, 33], [145, 33, 9], [23, 5, 5], [6, 0, 4], [60, 5, 8]], "<0.0001"),
                  ("marital status (4 levels)", [[191, 20, 39], [268, 28, 12], [71, 11, 12], [31, 4, 8]], "0.0002"),
                  ("education primary / secondary / tertiary / none", [[86, 9, 12], [142, 18, 12], [53, 2, 44], [67, 12, 14]], "<0.0001"),
                  ("occupation skilled / unskilled / unemployed", [[177, 18, 16], [248, 39, 42], [130, 6, 13]], "0.0112"),
                  ("smoking yes / no", [[193, 19, 17], [336, 42, 48]], "0.2073"),
                  ("drug usage yes / no", [[80, 8, 3], [453, 53, 59]], "0.0889"),
                  ("alcohol use yes / no", [[76, 8, 3], [436, 51, 59]], "0.0967"),
                  ("TB history (4 levels)", [[485, 51, 65], [58, 7, 5], [22, 4, 0], [4, 1, 1]], "0.4398"),
                  ("BMI normal / abnormal", [[232, 38, 46], [241, 19, 17]], "0.0002"),
                  ("cough extreme / mild / none", [[391, 56, 42], [104, 6, 17], [98, 0, 13]], "0.0005"),
                  ("cough duration <2 / >=2 weeks", [[6, 1, 2], [113, 6, 6]], "0.0658"),
                  ("chest pain yes / no", [[430, 54, 47], [162, 9, 25]], "0.0248"),
                  ("dyspnea yes / no", [[256, 47, 33], [336, 16, 39]], "<0.0001"),
                  ("hemoptysis yes / no", [[58, 6, 10], [534, 57, 62]], "0.5467"),
                  ("night sweat yes / no", [[333, 41, 42], [259, 22, 30]], "0.3958"),
                  ("weight loss yes / no", [[469, 62, 54], [123, 1, 18]], "0.0006"),
                  ("myalgia yes / no", [[130, 22, 18], [462, 41, 54]], "0.0654"),
                  ("fever yes / no", [[141, 23, 19], [451, 40, 53]], "0.0850")]:
    tab(lab, c, p, orient="rows: levels as printed; columns: TB-only / TB-HIV / TB-DM",
        notes="tertiary TB-DM printed 44 (6.8); 4 fits the row total 59" if lab.startswith("education") else None)
ctx(quote="Microscopy results across the three cohorts indicated a significant difference (χ² = 20.91, P = 0.007) in the distribution across the groups (Table 2). | Significance calculated with Pearson’s χ².",
    loc="results text|table header", src="table 2")
tab("microscopy grade 3+ / 2+ / 1+ / scanty / negative", [[67, 3, 5], [83, 7, 5], [128, 14, 28], [36, 9, 3], [234, 29, 26]], "0.007",
    statistic="χ² = 20.91", orient="rows: grades; columns: TB-only / TB-HIV / TB-DM")
ctx(test="chi-square test (statistic with df, test not named)", method="unspecified",
    quote="Overall lineage distribution did not differ significantly across cohorts (χ² = 17.44, df = 10, P = 0.065).", loc="results text", src="table 3")
LIN = [[4, 0, 2], [9, 2, 0], [4, 2, 0], [268, 23, 26], [8, 3, 0], [9, 0, 2]]
tab("MTBC lineage L1-L6 by cohort (6x3)", LIN, "0.065", statistic="χ² = 17.44",
    orient="rows: lineages 1-6; columns: TB-only / TB-DM / TB-HIV", notes="TB-DM column sums to 30, cohort n printed 29")
ctx(test="Fisher exact test (Fisher-Freeman-Halton)", method="exact", stat="prob",
    quote="Significance calculated with Fisher’s exact test (Fisher-Freeman-Halton exact test).", loc="table footnote", src="table 3")
tab("species M. tuberculosis / M. africanum by cohort", [[285, 26, 28], [17, 3, 2]], "0.493", orient="rows: species; columns: TB-only / TB-DM / TB-HIV")
tot = [sum(r[j] for r in LIN) for j in range(3)]
for i, p in enumerate(["0.155", "0.332", "0.387", "0.267", "0.081", "0.409"]):
    raw(f"Fisher exact test (Fisher-Freeman-Halton), lineage {i+1} vs other lineages by cohort (2x3)", [LIN[i], [t - x for t, x in zip(tot, LIN[i])]], p,
        ds="rebuilt: table 3 lineage rows; others = sum of the other lineage rows", recon="others per cohort = column sum of the 6 lineage rows minus this lineage",
        notes="rows: lineage / other lineages; columns: TB-only / TB-DM / TB-HIV; TB-DM lineages sum to 30 (cohort n printed 29)")
SUB = [("Cameroon", [169, 13, 16], "0.603"), ("Ghana", [19, 4, 1], "0.174"), ("Haarlem", [19, 1, 4], "0.250"),
       ("Uganda/Rwanda/SA", [12, 2, 0], "0.287"), ("LAM", [13, 2, 2], "0.443"), ("Others (New-1, X3)", [19, 1, 2], "1.000")]
stot = [sum(s[1][j] for s in SUB) for j in range(3)]
for name, y, p in SUB:
    raw(f"Fisher exact test (Fisher-Freeman-Halton), L4 sub-lineage {name} vs other classified sub-lineages by cohort (2x3)", [y, [t - x for t, x in zip(stot, y)]], p,
        ds="rebuilt: table 3 sub-lineage rows; others = sum of the other classified sub-lineages", recon="unclassified excluded as stated in the footnote",
        notes="rows: sub-lineage / other classified; columns: TB-only / TB-DM / TB-HIV; TB-only classified sub-lineages sum to 251 (268 - 15 = 253)")

# ---------------------------------------------------------------- 132
paper(132, "public health (antimicrobial resistance knowledge, students)", "counts", n_tests=6, n_with=5,
      note="Table 1 site comparisons (χ² in the table text; discipline printed without df, study format with df = 2 for a 2x2 table); previous antibiotic use by institution (χ²(2) = 2.56) without counts by site: counted, not recorded")
ctx(software="SPSS 29", test="Chi-square test of independence", method="asymptotic", stat="chisq",
    quote="Chi-square tests of independence were conducted to examine associations between institutional site and categorical variables. | Age differences were assessed using Welch’s t-test, and categorical variables using χ2 analyses.",
    loc="methods|table header", groups=("UCC", "ATU"), n=(131, 108), src="table 1")
tab("gender female / male / non-binary / prefer not to say", [[100, 25, 5, 1], [73, 28, 5, 2]], ".470", statistic="χ2(3) = 2.53")
tab("discipline area (6 levels)", [[96, 22, 9, 0, 4, 0], [66, 15, 2, 3, 13, 9]], ".045", statistic="χ2 = 4.02")
tab("year of study 1 / 2 / 3 / 4 / 5+", [[11, 12, 44, 48, 16], [40, 30, 16, 22, 0]], "< .001", statistic="χ2(4, N = 239) = 61.28")
tab("qualification level (4 levels)", [[0, 10, 92, 29], [3, 13, 86, 6]], "< .001", statistic="χ2(3) = 16.65")
tab("study format full-time / part-time", [[129, 2], [105, 3]], ".746", statistic="χ2(2) = 0.59")

# ---------------------------------------------------------------- 133
paper(133, "medicine (haematology, infusion reactions)", "counts",
      note="Table 1 rows with an 'Unknown' level recorded without the unknown level (this reproduces the printed p-values; with unknowns the p-values do not fit); Table 3 IRR incidence: methods say chi-square for nominal variables, the abstract says Student's t-test; Table 5 IRR by 4 premedication combinations (row percentages)")
ctx(software="SPSS 23.0", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Nominal variables are presented as numbers and percentages and were compared using the chi-square test.", loc="methods",
    groups=("high-dose corticosteroid", "low-dose corticosteroid"), n=(152, 64), src="table 1")
yn("sex male", 77, 35, "0.59")
tab("performance status 0 / >=1 (unknown excluded)", [[115, 36], [31, 20]], "0.034")
tab("Ann Arbor stage <III / >=III (unknown excluded)", [[35, 114], [5, 55]], "0.012")
tab("line untreated / relapsed", [[94, 58], [29, 35]], "0.025")
tab("bone marrow involvement yes / no (unknown excluded)", [[56, 90], [29, 26]], "0.066")
tab("splenomegaly yes / no (unknown excluded)", [[32, 118], [12, 52]], "0.67")
tab("B symptoms yes / no (unknown excluded)", [[20, 129], [10, 41]], "0.29")
tab("combination bendamustine / CHOP / CVP", [[127, 21, 4], [58, 4, 2]], "0.282")
yn("aprepitant", 58, 21, "0.46")
yn("azole antifungal drugs", 25, 3, "0.02")
yn("macrolide antibiotics", 1, 0, "0.52")
tab("antipyretic acetaminophen / NSAIDs", [[85, 67], [40, 24]], "0.37")
tab("corticosteroid DEX / HDC / PSL / mPSL", [[120, 0, 11, 21], [31, 28, 3, 2]], "< 0.01")
tab("histamine antagonist first / second / both generations", [[74, 67, 11], [56, 8, 0]], "< 0.01")
ctx(quote="Nominal variables are presented as numbers and percentages and were compared using the chi-square test. | The incidence rates of IRR in the high-dose and low-dose corticosteroid groups were investigated and compared using Student’s t-test.",
    loc="methods|abstract", src="table 3")
yn("infusion-related reaction (any grade)", 41, 31, "0.002", notes="abstract names Student's t-test for this comparison")
ctx(quote="Nominal variables are presented as numbers and percentages and were compared using the chi-square test.", loc="methods", src="table 5")
tab("IRR / no IRR by premedication combination (high/low dose x 1st/2nd generation antihistamine)", [[11, 27, 2, 17], [64, 40, 2, 23]], "< 0.01",
    orient="rows: IRR (n=57) / no IRR (n=129); columns: high+2nd, high+1st, low+2nd, low+1st")

# ---------------------------------------------------------------- 134
paper(134, "bioinformatics (hepatocellular carcinoma signatures)", "not_counts", 0, 0,
      note="chi-square named for categorical variables; no applied test on counts reported in text (figures only, no counts)")

# ---------------------------------------------------------------- 135
paper(135, "medicine (cardiac arrest trial protocol)", "not_research", 0, 0, note="trial protocol with empty result tables")

# ---------------------------------------------------------------- 136
paper(136, "neuroscience (motor-cognitive ageing, MRI)", "counts")
ctx(software="SPSS (PROCESS macro 2.16.3)", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Gender distribution across groups was compared using the chi-square test.", loc="methods",
    groups=("36-65 years", "66-90 years"), src="table 1")
tab("gender female / male", [[132, 81], [80, 46]], "0.780")

# ---------------------------------------------------------------- 137
paper(137, "biomedical engineering (EEG depression detection)", "no_counts", 1, 0,
      note="gender by group (12 HC, 8 MDD) chi-square p = 1.00; counts only in Figure 7 (image could not be fetched); sizes row")
sizes("Chi-square test, gender female / male, healthy controls (n=12) vs MDD (n=8) (2x2); p = 1.00", 2, 2, 20, method="asymptotic",
      software="not stated", quote="showed no evidence of gender imbalance (χ2 p = 1.00;", loc="results text", notes="counts in Figure 7 only")

# ---------------------------------------------------------------- 138
paper(138, "neuroscience (in vivo patch clamp, mice)", "no_counts", 2, 0,
      note="chi-square tests of peri-ripple firing rates before vs after ripples (n = 3-4 neurons); spike counts only in Figure 2; the table layout is not stated, so no sizes rows")

# ---------------------------------------------------------------- 139
paper(139, "agronomy (biochar, soil microbiome)", "not_counts", 0, 0, note="chi-squared only as linear mixed model Wald statistics; PERMANOVA")

# ---------------------------------------------------------------- 140
paper(140, "immunology (mouse ozone model)", "not_counts", 0, 0, note="t-test / Mann-Whitney on continuous data")

# ---------------------------------------------------------------- 141
paper(141, "developmental biology (planar cell polarity, Xenopus)", "not_counts", 0, 0, note="Kuiper two-sample test on polarity angles (continuous); Wilcoxon on measurements")

# ---------------------------------------------------------------- 142
paper(142, "medical education (CPR knowledge survey)", "counts")
ctx(software="SPSS 27", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Associations between categorical variables were analyzed using the chi-square test or Fisher’s exact test when appropriate. | Chi-square test was used.",
    loc="methods|table header", groups=("good knowledge", "poor knowledge"), n=(92, 50), src="table 2")
tab("gender male / female", [[41, 51], [21, 29]], "0.768")
yn("previous CPR training", 85, 41, "0.061")
yn("ever performed CPR", 41, 11, "0.008")

# ---------------------------------------------------------------- 143
paper(143, "medicine (orthopaedic trauma, surgical site infection)", "counts")
ctx(software="R 4.3.2", test=AS, method="unspecified", stat="chisq",
    quote="Categorical variables were expressed as numbers (%) and analysed with the chi-square test or Fisher’s exact test.", loc="methods",
    groups=("non-SSI", "SSI"), n=(1257, 57), src="table 1")
tab("sex man / woman", [[902, 355], [45, 12]], "0.287")
tab("residence urban / rural", [[891, 366], [40, 17]], "1.000")
yn("alcohol use", 838, 45, "0.052")
yn("currently smoking", 436, 28, "0.031")
tab("CCI 0 / 1-2 / >=3", [[348, 629, 280], [16, 30, 11]], "0.889")
for lab, a, b, p in [("hypertension", 334, 15, "1.000"), ("diabetes", 106, 9, "0.054"), ("cerebrovascular disease", 65, 4, "0.522"),
                     ("heart disease", 88, 7, "0.178"), ("chronic respiratory disease", 6, 0, "1.000"), ("liver disease", 45, 1, "0.703"),
                     ("kidney disease", 47, 4, "0.264"), ("malignancy", 17, 1, "1.000")]:
    yn(lab, a, b, p)
tab("mechanism high fall / traffic / fall down", [[424, 437, 396], [17, 16, 24]], "0.238")
tab("surgical delay <2 / 2-5 / >=6 days", [[730, 280, 247], [21, 16, 20]], "0.003")
tab("Ruedi-Allgower I / II / III", [[211, 510, 536], [8, 16, 33]], "0.075")
tab("Tscherne grade 0 / 1 / 2 / 3", [[211, 572, 313, 161], [5, 18, 18, 16]], "0.002")
tab("ASA I / II / III / IV", [[130, 892, 233, 2], [6, 37, 14, 0]], "0.539")
tab("anesthesia general / regional", [[878, 379], [43, 14]], "0.384")
tab("fixation plate / screws / CRIF", [[900, 128, 229], [41, 7, 9]], "0.820")
tab("approach single / multiple incisions", [[917, 340], [37, 20]], "0.218")
tab("bone graft no / yes", [[1143, 114], [49, 8]], "0.252")
tab("antibiotic 1st / 2nd / 3rd cephalosporin / other", [[1064, 49, 77, 67], [51, 1, 3, 2]], "0.747")

# ---------------------------------------------------------------- 144
paper(144, "public health (menopause KAP survey, health workers)", "counts",
      note="Tables 7 and 9: characteristic levels (rows) by knowledge / practice level (columns); asterisk = Fisher, other rows χ²; professional title and IUD rows p = N/A; Table 8 and 11-12 p-values come with prevalence ratios (regression), only the two Fisher rows of Table 8 recorded; typos copied as printed: Table 7 OCP 'No' poor 2 (3.39) (13 fits n = 384), Table 9 OCP 'No' poor 5 (26.32) (60 fits)")
Q144 = "The χ2 test or Fisher’s exact test was applied to examine associations between categorical variables, and independent-sample t-tests or ANOVA were used for continuous variables where appropriate. | Asterisks (*) indicate variables tested with Fisher’s exact test."
def k144(lab, m, p, fisher, src, outcome, note=None):
    if fisher:
        ctx(test="Fisher exact test", method="exact", stat="prob")
    else:
        ctx(test="Chi-square test", method="asymptotic", stat="chisq")
    raw(f"{'Fisher exact test' if fisher else 'Chi-square test'}, {lab} by {outcome} ({len(m)}x{len(m[0])})", m, p,
        ds=f"{src}, exact", quote=Q144, loc="methods|table footnote", software="Stata 14.2",
        notes=(f"rows: {lab}; columns: {outcome}" if len(m[0]) == 2 else f"rows: {lab}; columns: {outcome} poor / average / good") + ("; " + note if note else ""))
KNOW = "knowledge"
for lab, m, p, f, note in [
    ("department admin / clinical / paraclinical", [[6, 17, 33], [8, 62, 231], [1, 13, 32]], "0.015", True, None),
    ("age 40-45 / 46-50 / 51-55 / 56-60", [[9, 51, 173], [3, 22, 64], [3, 17, 50], [0, 2, 10]], "0.988", True, None),
    ("residence HCMC / province", [[14, 92, 292], [1, 0, 4]], "0.115", True, None),
    ("education (5 levels)", [[3, 15, 38], [7, 64, 175], [1, 2, 59], [1, 1, 6], [3, 10, 18]], "< 0.001", True, None),
    ("ethnicity Kinh / Chinese", [[15, 89, 289], [0, 3, 7]], "0.8", True, None),
    ("marital single / widowed / divorced / married", [[2, 11, 28], [1, 2, 4], [1, 7, 25], [11, 72, 239]], "0.589", True, None),
    ("children none / one / two / >2", [[2, 18, 33], [4, 16, 56], [8, 55, 197], [1, 3, 10]], "0.337", True, None),
    ("condom yes / no", [[5, 13, 69], [10, 79, 227]], "0.087", False, None),
    ("oral contraceptive pills yes / no", [[2, 2, 15], [2, 90, 281]], "0.134", False, "No row poor printed 2 (3.39); 13 fits n = 384"),
    ("implant yes / no", [[1, 5, 14], [14, 87, 282]], "0.73", False, None),
    ("Ogino method yes / no", [[1, 6, 19], [14, 86, 277]], "1.00", False, None),
    ("withdrawal yes / no", [[1, 1, 12], [14, 91, 284]], "0.257", False, None),
    ("sterilization yes / no", [[0, 5, 10], [15, 87, 286]], "0.643", False, None),
    ("any contraceptive yes / no", [[9, 50, 166], [6, 42, 130]], "0.906", False, None),
    ("comorbidities yes / no", [[4, 18, 98], [11, 74, 198]], "0.039", False, None),
    ("menopausal status (4 levels)", [[10, 50, 153], [3, 26, 88], [1, 10, 37], [1, 6, 18]], "0.961", False, None),
    ("gynaecological history yes / no", [[2, 13, 69], [13, 79, 227]], "0.145", False, None)]:
    k144(lab, m, p, f, "table 7", KNOW, note)
k144("residence HCMC / province", [[140, 258], [0, 5]], "0.168", True, "table 8", "attitude (negative / positive)")
k144("ethnicity Kinh / Chinese", [[139, 254], [1, 9]], "0.175", True, "table 8", "attitude (negative / positive)")
PRAC = "practice"
for lab, m, p, f, note in [
    ("department admin / clinical / paraclinical", [[12, 22, 22], [44, 139, 118], [6, 20, 20]], "0.682", False, None),
    ("age 40-45 / 46-50 / 51-55 / 56-60", [[36, 108, 88], [14, 41, 34], [12, 26, 32], [0, 6, 6]], "0.628", False, None),
    ("residence HCMC / province", [[61, 180, 157], [1, 1, 3]], "0.470", True, None),
    ("education (5 levels)", [[8, 27, 21], [34, 118, 94], [13, 16, 33], [2, 3, 3], [5, 17, 9]], "0.083", True, None),
    ("ethnicity Kinh / Chinese", [[58, 178, 157], [4, 3, 3]], "0.123", False, "Kinh average printed 178 (4.29)"),
    ("marital single / widowed / divorced / married", [[6, 21, 14], [2, 2, 3], [7, 12, 14], [47, 146, 129]], "0.692", True, None),
    ("children none / one / two / >2", [[7, 26, 20], [15, 35, 26], [36, 112, 112], [4, 8, 2]], "0.267", False, None),
    ("condom yes / no", [[7, 45, 35], [55, 136, 125]], "0.07", False, None),
    ("oral contraceptive pills yes / no", [[2, 5, 12], [5, 176, 148]], "0.111", False, "No row poor printed 5 (26.32); 60 fits n = 384"),
    ("implant yes / no", [[0, 10, 10], [62, 171, 150]], "0.104", False, None),
    ("intrauterine device yes / no", [[8, 23, 22], [54, 158, 138]], "0.979", False, None),
    ("Ogino method yes / no", [[2, 15, 9], [60, 166, 151]], "0.374", False, "No row average printed 166 (144.03)"),
    ("withdrawal yes / no", [[2, 5, 7], [60, 176, 153]], "0.764", False, None),
    ("sterilization yes / no", [[4, 9, 2], [58, 172, 158]], "0.09", False, None),
    ("any contraceptive yes / no", [[25, 108, 92], [37, 73, 68]], "0.026", False, None),
    ("comorbidities yes / no", [[17, 45, 58], [45, 136, 102]], "0.068", False, None),
    ("menopausal status (4 levels)", [[40, 93, 80], [11, 59, 47], [7, 15, 26], [4, 14, 7]], "0.073", False, None),
    ("gynaecological history yes / no", [[10, 34, 40], [52, 147, 120]], "0.255", False, None)]:
    k144(lab, m, p, f, "table 9", PRAC, note)
k144("knowledge level poor / average / good", [[9, 4, 2], [22, 48, 22], [31, 129, 136]], "< 0.001", False, "table 13", PRAC)

# ---------------------------------------------------------------- 145
paper(145, "medicine (ophthalmology, epiretinal membrane)", "counts", note="Table 7 dominant-eye tests; new-onset (-) row prints 12 (52%)/13 (48%) of 25 (percentages swapped)")
ctx(software="JMP 14", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="The chi-square test was used for statistical analysis of the distribution of dominant eyes. | Chi-square test.",
    loc="methods|table footnote", src="table 7")
tab("dominant eye affected / unaffected, preoperative binocular metamorphopsia (+) (n=13) vs (-) (n=32)", [[5, 8], [12, 20]], "1.000",
    orient="rows: BM (+) / BM (-); columns: dominant eye affected / unaffected")
tab("dominant eye affected / unaffected, new-onset binocular metamorphopsia (+) (n=7) vs (-) (n=25)", [[0, 7], [12, 13]], "0.006",
    orient="rows: new-onset BM (+) / (-); columns: dominant eye affected / unaffected")

# ---------------------------------------------------------------- 146
paper(146, "biology (muscle regeneration, mice)", "not_counts", 0, 0, note="Mann-Whitney / Kruskal-Wallis on continuous measurements")

# ---------------------------------------------------------------- 147
paper(147, "medicine (orthopaedics, knee arthroplasty)", "counts")
ctx(software="SPSS 31.0 and R 4.5.1", test=AS, method="unspecified", stat="chisq",
    quote="Baseline characteristics across PNI quartiles were compared using one-way analysis of variance for normally distributed continuous variables, the Kruskal–Wallis test for non-normally distributed variables, and the chi-square test or Fisher’s exact test for categorical variables.",
    loc="methods", groups=("PNI Q1", "Q2", "Q3", "Q4"), src="table 1")
tab("sex male / female by PNI quartile", [[57, 33, 36, 41], [60, 80, 81, 76]], "0.008", orient="rows: male / female; columns: PNI Q1-Q4")
tab("diabetes yes / no by PNI quartile", [[44, 60, 34, 69], [73, 53, 83, 48]], "< 0.001", orient="rows: yes / no; columns: PNI Q1-Q4")

# ---------------------------------------------------------------- 148
paper(148, "oncology (CRISPR screen, renal cell carcinoma)", "not_counts", 0, 0, note="screen p-values and Mann-Whitney on numeric values; no test on counts table")

# ---------------------------------------------------------------- 149
paper(149, "public health (cervical screening, HIV, PHIA surveys)", "counts", n_tests="~60", n_with=40,
      note="Table 1 by HIV status (negative / unknown / positive) for pooled data and 6 countries; unweighted counts; 'Missing' level rows excluded (unclear whether they entered the tests); the 25-34 age row is absent for pooled, Ethiopia, Malawi and Rwanda and is derived as n minus the other two age rows; Rwanda age (unknown column suppressed) and Ethiopia residence (urban only) not recorded; Rwanda wealth Q3 unknown cell blank, read as 0; Figure 1 screening tests by age group (percentages only) not recorded")
ctx(software="Stata 14.0", test="Pearson chi-squared test", method="asymptotic", stat="chisq",
    quote="We described the sample with descriptive statistics and assessed differences in rates of screening for women aged 15‒24, 25‒34 and 35‒49 years by HIV status with chi squared tests. | Pearson chi squared p-value",
    loc="methods|table footnote", groups=("HIV negative", "unknown", "positive"), src="table 1")
D149 = {
 "pooled": dict(n=(62171, 4328, 6680), age=([27278, 1677, 917], None, [15591, 1173, 3374]), agep="< 0.001", scr=([4022, 525, 1179], "< 0.001"),
                mar=([20094, 1107, 802], [41990, 3211, 5876], "< 0.001"), res=([34682, 2261, 3377], [27489, 2067, 3303], "< 0.001"),
                edu=([[5819, 458, 618], [30611, 1838, 3370], [21493, 1615, 2420], [4204, 415, 268]], "< 0.001"),
                wea=([[11122, 791, 1048], [11392, 700, 1001], [11967, 708, 1281], [12260, 863, 1542], [15381, 1265, 1801]], "< 0.001")),
 "Ethiopia": dict(n=(9796, 508, 398), age=([4573, 211, 36], None, [2036, 121, 208]), agep="< 0.001", scr=([297, 35, 53], "< 0.001"),
                mar=([3591, 184, 37], [6187, 322, 361], "< 0.001"), res=None,
                edu=([[1369, 88, 94], [3559, 151, 186], [2812, 141, 84], [2041, 128, 32]], "< 0.001"),
                wea=([[1616, 100, 68], [1676, 85, 71], [1943, 94, 90], [2138, 108, 98], [2423, 121, 71]], "0.08")),
 "Malawi": dict(n=(7578, 1251, 1328), age=([3368, 523, 172], None, [1787, 302, 645]), agep="< 0.001", scr=([653, 155, 262], "< 0.001"),
                mar=([1819, 250, 97], [5759, 1001, 1231], "< 0.001"), res=([4780, 796, 665], [2798, 455, 663], "< 0.001"),
                edu=([[596, 169, 155], [4529, 688, 782], [2126, 325, 340], [323, 69, 51]], "< 0.001"),
                wea=([[918, 198, 150], [1080, 185, 156], [1241, 180, 177], [1562, 213, 240], [2777, 475, 605]], "< 0.001")),
 "Rwanda": dict(n=(14099, 35, 492), age=None, agep=None, scr=([930, 4, 50], "0"),
                mar=([6139, 16, 114], [7958, 19, 378], "< 0.001"), res=([10563, 7, 291], [3536, 28, 201], "< 0.001"),
                edu=([[995, 1, 74], [8310, 7, 320], [4171, 12, 88], [611, 15, 10]], "< 0.001"),
                wea=([[2547, 3, 74], [2571, 1, 66], [2614, 0, 84], [2663, 4, 117], [3697, 27, 151]], "< 0.001")),
 "Tanzania": dict(n=(13772, 618, 1065), age=([5762, 190, 145], [4276, 240, 379], [3734, 188, 541]), agep="< 0.001", scr=([498, 47, 144], "< 0.001"),
                mar=([3433, 155, 120], [10326, 461, 945], "< 0.001"), res=([9020, 315, 586], [4752, 303, 479], "< 0.001"),
                edu=([[2205, 74, 192], [8286, 332, 751], [3131, 189, 119], [143, 23, 1]], "< 0.001"),
                wea=([[2802, 77, 164], [2821, 82, 190], [3015, 129, 279], [2568, 157, 260], [2560, 173, 172]], "< 0.001")),
 "Zambia": dict(n=(8529, 1044, 1522), age=([3911, 420, 237], [2570, 342, 534], [2048, 282, 751]), agep="< 0.001", scr=([816, 155, 342], "< 0.001"),
                mar=([2721, 305, 230], [5758, 733, 1290], "< 0.001"), res=([4784, 601, 604], [3745, 443, 918], "< 0.001"),
                edu=([[531, 109, 73], [3887, 446, 664], [3547, 392, 668], [562, 95, 117]], "< 0.001"),
                wea=([[1396, 210, 139], [1562, 202, 175], [1668, 175, 324], [1823, 212, 441], [2044, 244, 436]], "< 0.001")),
 "Zimbabwe": dict(n=(8397, 872, 1875), age=([3693, 325, 251], [2521, 274, 648], [2183, 273, 976]), agep="< 0.001", scr=([828, 129, 328], "< 0.001"),
                mar=([2391, 197, 204], [6002, 675, 1671], "< 0.001"), res=([5535, 542, 1231], [2862, 330, 644], "0.08"),
                edu=([[123, 17, 30], [2040, 214, 667], [5706, 556, 1121], [524, 85, 57]], "< 0.001"),
                wea=([[1843, 203, 453], [1682, 145, 343], [1486, 130, 327], [1506, 169, 386], [1880, 225, 366]], "< 0.001")),
}
OR149 = "columns: HIV negative / unknown / positive"
for st, d in D149.items():
    n = d["n"]
    if d["age"]:
        a1, a2, a3 = d["age"]
        if a2 is None:
            a2 = [m - x - z for m, x, z in zip(n, a1, a3)]
            raw(f"Pearson chi-squared test, age 15-24 / 25-34 / 35-49 by HIV status, {st} (3x3)", [a1, a2, a3], d["agep"],
                ds="table 1, derived: 25-34 row = n minus the other age rows", notes=f"rows: age groups; {OR149}; 25-34 row not printed, derived")
        else:
            raw(f"Pearson chi-squared test, age 15-24 / 25-34 / 35-49 by HIV status, {st} (3x3)", [a1, a2, a3], d["agep"],
                ds="table 1, exact", notes=f"rows: age groups; {OR149}")
    y, p = d["scr"]
    ynk(f"cervical pre-cancer screened by HIV status, {st}", y, n=n, p=p)
    no, yes, p = d["mar"]
    raw(f"Pearson chi-squared test, ever married no / yes by HIV status, {st} (2x3)", [no, yes], p, ds="table 1, exact",
        notes=f"rows: no / yes (missing row excluded); {OR149}")
    if d["res"]:
        r1, r2, p = d["res"]
        raw(f"Pearson chi-squared test, residence rural / urban by HIV status, {st} (2x3)", [r1, r2], p, ds="table 1, exact", notes=f"rows: rural / urban; {OR149}")
    m, p = d["edu"]
    raw(f"Pearson chi-squared test, education none / primary / secondary / higher by HIV status, {st} (4x3)", m, p, ds="table 1, exact",
        notes=f"rows: education levels (missing row excluded); {OR149}")
    m, p = d["wea"]
    raw(f"Pearson chi-squared test, wealth quintile Q1-Q5 by HIV status, {st} (5x3)", m, p, ds="table 1, exact",
        notes=f"rows: wealth quintiles (missing row excluded); {OR149}" + ("; unknown Q3 blank, read as 0" if st == "Rwanda" else ""))

# ---------------------------------------------------------------- 150
paper(150, "psychiatry (antipsychotic side-effect scale validation)", "not_counts", 0, 0, note="Wilcoxon rank-sum on GASS total scores (continuous)")

# ---------------------------------------------------------------- 151
paper(151, "sleep research (study protocol appraisal, submarine crew)", "not_counts", 0, 0,
      note="Friedman / Wilcoxon signed-rank on paired satisfaction ratings and compliance, Mann-Whitney on compliance; no per-level counts with a test")

# ---------------------------------------------------------------- 152
paper(152, "genomics (maize lncRNA)", "not_counts", 0, 0, note="Mann-Whitney / Wilcoxon on genomic measures (continuous)")

# ---------------------------------------------------------------- 153
paper(153, "psychology (social media addiction scale validation)", "not_counts", 0, 0, note="chi-square only as SEM/CFA fit; Yuen t / Kruskal-Wallis on scale scores")

# ---------------------------------------------------------------- 154
paper(154, "dentistry (CAD-CAM materials)", "not_counts", 0, 0, note="ANOVA on continuous measures; KS only as normality test")

# ---------------------------------------------------------------- 155
paper(155, "dentistry (survey, magnification devices)", "no_counts", 6, 0,
      note="Table 3 lists 6 chi-square tests (χ², df, p) of demographic variables by use / perception; the cross-tabulations are not printed; sizes rows with n = 159 and the levels of Tables 1-2 (perception treated as binary from df = 3)")
ctx(software="not stated", method="asymptotic",
    quote="The chi-square test was applied to analyze relationships among categorical data, with a significance level set at p < 0.05.", loc="methods")
for lab, k, r, fam in [("gender by ever-use of magnification; χ² = 5.01, df 1, p = 0.025", 2, 2, "contingency_2xk"),
                       ("professional experience (4 levels) by ever-use; χ² = 9.55, df 3, p = 0.023", 4, 2, "contingency_2xk"),
                       ("age group (6 levels) by ever-use; χ² = 13.19, df 5, p = 0.022", 6, 2, "contingency_2xk"),
                       ("academic title (6 levels) by ever-use; χ² = 9.70, df 5, p = 0.084", 6, 2, "contingency_2xk"),
                       ("academic title (6 levels) by frequency of use (5 levels); χ² = 29.59, df 20, p = 0.077", 6, 5, "contingency_rxc"),
                       ("professional experience (4 levels) by perception that magnification improves quality; χ² = 10.26, df 3, p = 0.016", 4, 2, "contingency_2xk")]:
    sizes(f"Chi-square test, {lab}", k, r, 159, family=fam, notes="cross-tabulation not printed")

# ---------------------------------------------------------------- 156
paper(156, "psychology (smoking cessation training, qualitative)", "counts", n_tests=22, n_with=20,
      note="Table 3 items at posttest (EG n = 50, CG n = 49 from the percentages); Table 4: tests of participants mentioning a theme among those who gave feedback (45 / 42 immediate, 33 / 30 long-term), this layout reproduces the printed χ² 13.69, 9.77 and 3.52; feedback provision by condition (χ² = 0.94) and VR vs app trial (χ² = 5.83) without counts: counted, not recorded")
ctx(software="not stated", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Group differences regarding proportions were analyzed using chi-square tests", loc="table footnote",
    groups=("EG (ApBM)", "CG (sham)"), n=(50, 49), src="table 3")
for lab, a, b, p in [("training setup was clear", 50, 47, ".15"), ("training was easy to perform", 47, 46, ".98"),
                     ("noticed positive effects", 37, 24, ".01"), ("progress in reaction times", 36, 29, ".18"),
                     ("beneficial in quitting smoking", 22, 15, ".17"), ("beneficial in reducing smoking", 42, 30, ".01"),
                     ("applicable to everyday situations", 30, 17, ".01"), ("difficult to motivate myself", 14, 18, ".35"),
                     ("training should continue", 44, 39, ".26")]:
    yn(lab, a, b, p)
ctx(quote="Differences between groups were analyzed using chi-square tests. | In cases where the expected cell frequencies fell below 5, no statistical tests were conducted.",
    loc="table footnote", src="table 4")
for lab, a, b, p, n in [("theme beneficial smoking-related effects, immediate feedback", 17, 8, ".05", (45, 42)),
                        ("theme insufficient effects, immediate", 7, 6, ".87", (45, 42)),
                        ("theme perceived mechanisms of action, immediate", 14, 10, ".45", (45, 42)),
                        ("theme impeding factors, immediate", 19, 34, "<.001", (45, 42)),
                        ("theme training-specific positive feedback, immediate", 11, 8, ".54", (45, 42)),
                        ("theme training-specific suggestions for improvement, immediate", 35, 19, ".002", (45, 42)),
                        ("theme beneficial smoking-related effects, 4-year", 21, 12, ".06", (33, 30)),
                        ("theme insufficient effects, 4-year", 6, 9, ".27", (33, 30)),
                        ("theme training-specific positive feedback, 4-year", 8, 4, ".27", (33, 30)),
                        ("theme general positive feedback, 4-year", 18, 11, ".16", (33, 30)),
                        ("theme attribution on external factors, 4-year", 7, 7, ".84", (33, 30))]:
    yn(lab, a, b, p, n=n, notes="denominator = participants who gave feedback (layout reproduces the printed χ² values)")

# ---------------------------------------------------------------- 157
paper(157, "nursing (AI documentation evaluation tool)", "not_counts", 0, 0, note="Bartlett chi-square (sphericity), ANOVA / Tukey on ratings")

# ---------------------------------------------------------------- 158
paper(158, "medicine (HIV, cognition biomarker)", "not_counts", 0, 0, note="Mann-Whitney on suPAR levels (continuous); regression")

# ---------------------------------------------------------------- 159
paper(159, "microbiology (farmhouse yeast genomics)", "not_counts", 0, 0, note="Mann-Whitney on strain diversity measures; genomic analyses")

# ---------------------------------------------------------------- 160
paper(160, "computer science (multilabel feature selection)", "not_counts", 0, 0, note="chi-square only as feature scoring; Wilcoxon signed-rank on accuracies")

# ---------------------------------------------------------------- 161
paper(161, "plastic surgery (cutaneous malignancies, melanoma)", "counts",
      note="Table 3 Fisher tests: smoking row prints the same counts as hypertension (8 (32.0) vs 20 (64.5)) with p = 0.737; recurrence and survival 3-year rates rebuilt as counts of 25 / 31 (36.0% = 9/25, 35.5% = 11/31, 76.0% = 19/25, 80.6% = 25/31), the rates may be Kaplan-Meier estimates")
ctx(software="SPSS", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Categorical variables were presented as counts and percentages and compared using chi-square or Fisher exact tests.", loc="methods|table header",
    groups=("BCC", "SCC", "MM", "others"), src="table 1")
tab("anatomic site head and neck / trunk / extremity / acral by tumour group", [[427, 320, 8, 7], [17, 53, 17, 8], [10, 27, 12, 6], [1, 25, 19, 3]],
    "1.05×10−44", orient="rows: sites; columns: BCC / SCC / MM / others", notes="p printed 1.05×10−44")
tab("sex male / female by tumour group", [[271, 289, 28, 10], [184, 136, 28, 14]], "0.005", orient="rows: male / female; columns: BCC / SCC / MM / others")
ctx(groups=("period A 2000-2017", "period B 2018-2022"), n=(25, 31), src="table 2")
tab("melanoma site head and neck / trunk / extremity / acral, period A vs B", [[7, 5, 6, 7], [1, 12, 6, 12]], "0.043")
ctx(test="Fisher exact test", method="exact", stat="prob",
    quote="For comparisons of comorbidities and social history between Groups A and B, Fisher exact test and odds ratios (ORs) with 95% CIs were applied. | p<0.05 is considered statistically significant (Fisher exact test).",
    loc="methods|table footnote")
tab("melanoma sex male / female, period A vs B", [[10, 15], [18, 13]], "0.282", quote="Categorical variables were presented as counts and percentages and compared using chi-square or Fisher exact tests.", loc="methods|table header")
ctx(src="table 3")
for lab, a, b, p in [("hypertension", 8, 20, "0.031"), ("diabetes", 2, 11, "0.024"), ("lung disease", 4, 0, "0.034"), ("heart disease", 1, 0, "0.447"),
                     ("cerebral disease", 2, 2, "1.000"), ("cancer", 4, 2, "0.391"), ("bone disease", 3, 8, "0.311"), ("alcohol", 1, 6, "0.117"),
                     ("smoking", 8, 20, "0.737")]:
    yn(lab, a, b, p, notes="same counts as hypertension printed" if lab == "smoking" else None)
ctx(quote="Differences between periods were not statistically significant (Fisher exact test: p=1.000 for recurrence; p=0.750 for survival).", loc="results text", src="results text")
raw("Fisher exact test, 3-year recurrence, melanoma period A (n=25) vs B (n=31) (2x2)", [[9, 16], [11, 20]], "1.000", family="contingency_2xk",
    ds="rebuilt from percentages (36.0% of 25, 35.5% of 31)", recon="9/25 = 36.0%, 11/31 = 35.5%; unique integers; rates may be Kaplan-Meier estimates",
    notes="rows: period A / B; columns: recurrence yes / no")
raw("Fisher exact test, 3-year survival, melanoma period A (n=25) vs B (n=31) (2x2)", [[19, 6], [25, 6]], "0.750", family="contingency_2xk",
    ds="rebuilt from percentages (76.0% of 25, 80.6% of 31)", recon="19/25 = 76.0%, 25/31 = 80.6%; unique integers; rates may be Kaplan-Meier estimates",
    notes="rows: period A / B; columns: alive / dead")

# ---------------------------------------------------------------- 162
paper(162, "bioinformatics (kidney cancer lncRNA signature, TCGA)", "counts",
      note="Table 1 test vs train split; 'Unknown' levels excluded (this reproduces the printed p-values: stage 0.033, M 0.398 and N 1.000 with Yates); test named with a LaTeX chi-square formula in the methods")
ctx(software="R 4.5.0 and GraphPad Prism 9", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="Between-group comparisons were conducted using Student’s t-test or the Mann–Whitney U test as appropriate, while categorical variables were compared using the", loc="methods",
    groups=("test set", "train set"), src="table 1")
tab("age <=65 / >65", [[182, 84], [167, 100]], "0.182")
tab("gender female / male", [[95, 171], [93, 174]], "0.902")
tab("grade G1 / G2 / G3 / G4 (unknown excluded)", [[7, 114, 103, 38], [7, 115, 103, 38]], "0.996")
tab("stage I / II / III / IV (unknown excluded)", [[144, 30, 47, 43], [123, 27, 76, 40]], "0.033")
tab("T stage T1-T4", [[137, 37, 87, 5], [135, 32, 94, 6]], "0.865")
tab("M stage M0 / M1 (unknown excluded)", [[210, 44], [212, 35]], "0.398")
tab("N stage N0 / N1 (unknown excluded)", [[121, 8], [119, 8]], "1.000")

# ---------------------------------------------------------------- 163
paper(163, "medicine (intensive care, end-of-life decisions)", "not_counts", 0, 0, note="chi-square / Fisher named for univariate analysis; descriptive tables only, no test result reported in the main text")

# ---------------------------------------------------------------- 164
paper(164, "public health (food allergy, preschool children)", "counts",
      note="Tables 1-2: food allergy cases among respondents per level; no-allergy counts derived (respondents minus cases); damp exposure during pregnancy p printed '<0.012'")
ctx(software="SPSS 25.0", test="Chi-square test", method="asymptotic", stat="chisq",
    quote="The Chi-square (χ2) test was employed for univariate analysis, while multivariate logistic regression analysis was utilized to examine the indoor factors influencing food allergy prevalence in children.",
    loc="methods", src="table 1")
def fa(lab, levels, ns, cases, st, p, src):
    ctx(groups=tuple(levels), src=src)
    ynk(f"food allergy by {lab}", cases, n=tuple(ns), p=p, statistic=f"χ2 = {st}")
for lab, lv, ns, cs, st, p in [
    ("nationality", ["Han", "other"], [2884, 165], [257, 25], "7.241", "0.007"),
    ("gender", ["boys", "girls"], [1693, 1356], [162, 120], "0.464", "0.496"),
    ("age", ["3 y", "4 y", "5 y", "6 y"], [695, 1145, 793, 416], [53, 97, 80, 52], "8.909", "0.031"),
    ("mode of birth", ["natural", "cesarean"], [1970, 1079], [175, 107], "0.887", "0.346"),
    ("breast-feeding", ["<6 months", ">=6 months"], [1260, 1789], [106, 176], "1.789", "0.181"),
    ("mother's education", ["below college", "college and above"], [1272, 1777], [85, 197], "17.128", "<0.001"),
    ("father's education", ["below junior college", "junior college and above"], [1163, 1886], [82, 200], "10.824", "0.001"),
    ("family allergy history", ["yes", "no"], [985, 2064], [166, 116], "100.232", "<0.001"),
    ("start age for group care", ["<3 y", ">=3 y"], [882, 2167], [98, 184], "5.127", "0.024"),
    ("only child", ["yes", "no"], [866, 2183], [103, 179], "10.080", "0.001")]:
    fa(lab, lv, ns, cs, st, p, "table 1")
NY = ["no", "yes"]
for lab, lv, ns, cs, st, p in [
    ("type of residence", ["apartment", "villa", "other"], [1846, 506, 697], [199, 39, 44], "13.747", "0.001"),
    ("nighttime summer ventilation", NY, [217, 2832], [30, 252], "5.828", "0.016"),
    ("winter heating", NY, [2234, 815], [200, 82], "0.875", "0.350"),
    ("furniture purchased pre-pregnancy", NY, [2566, 483], [214, 68], "15.950", "<0.001"),
    ("home renovations pre-pregnancy", NY, [2841, 208], [250, 32], "10.012", "0.002"),
    ("furniture purchased during pregnancy", NY, [2780, 269], [240, 42], "14.238", "<0.001"),
    ("home renovations during pregnancy", NY, [2910, 139], [260, 22], "7.509", "0.006"),
    ("furniture purchased in child's first year", NY, [2733, 316], [228, 54], "25.814", "<0.001"),
    ("home renovations in child's first year", NY, [2899, 150], [252, 30], "21.725", "<0.001"),
    ("home renovations in past 12 months", NY, [2831, 218], [250, 32], "8.248", "0.004"),
    ("mould on surfaces pre-pregnancy", NY, [2721, 328], [227, 55], "24.758", "<0.001"),
    ("damp exposure pre-pregnancy", NY, [2749, 300], [229, 53], "28.090", "<0.001"),
    ("mould on surfaces during pregnancy", NY, [2794, 255], [234, 48], "30.393", "<0.001"),
    ("damp exposure during pregnancy", NY, [2801, 248], [233, 49], "35.521", "<0.012"),
    ("mould on surfaces in child's first year", NY, [2787, 262], [237, 42], "21.456", "<0.001"),
    ("damp exposure in child's first year", NY, [2823, 226], [241, 41], "22.997", "<0.001"),
    ("mould on surfaces in last 12 months", NY, [2808, 241], [247, 35], "8.672", "0.003"),
    ("damp exposure in last 12 months", NY, [2842, 207], [248, 34], "13.625", "<0.001"),
    ("pet ownership", NY, [2718, 331], [234, 48], "12.205", "<0.001"),
    ("cleaning frequency", ["1/day", "2-3/week", "1/week", "<1/week"], [1015, 1288, 642, 104], [71, 118, 80, 13], "15.356", "0.002"),
    ("kitchen ventilation", NY, [89, 2960], [7, 275], "0.209", "0.647"),
    ("bathroom ventilation", NY, [125, 2924], [7, 275], "2.068", "0.150"),
    ("musty odor presence", NY, [2778, 271], [243, 39], "9.370", "0.002"),
    ("tobacco odor presence", NY, [2750, 299], [245, 37], "3.859", "0.049"),
    ("perception of dry air", NY, [2191, 858], [182, 100], "8.235", "0.004"),
    ("perception of humid air", NY, [1899, 1150], [150, 132], "10.933", "0.001"),
    ("exposure to passive smoking", NY, [2077, 972], [165, 117], "13.215", "<0.001")]:
    fa(lab, lv, ns, cs, st, p, "table 2")
