# dentsport_h: quotes for old rows and new rows (part old_field_2)

# 1 Daher 2012
d = "10.1186/1472-6831-12-21"
Q[d] = ("We initially considered RA practice as a dependent variable, and tested associations with independent variables using non-parametric Mann–Whitney U and chi-square tests. | Significant difference between groups at the P < 0.05 level.", "methods|table footnote")
_done = {"Fearful patients", "Anxious patients", "Disruptive patients", "Physically compromised patients", "Mentally compromised patients", "Medically compromised patients"}
for r in table(d, "Table 2")[3:]:
    if len(r) < 3 or not r[1]:
        continue
    item = r[0].rstrip("*").strip()
    if item in _done:
        continue
    a, b = num(r[1]), num(r[2])
    sig = r[0].endswith("***")
    short = re.sub(r"[^a-z]", "", item.lower())[:8]
    new(d, "dentsport_h-daher_" + short, test_reported="chi-square (methods: Mann-Whitney U and chi-square tests for RA practice); RA practice yes (n=90) vs no (n=36): " + ("indication " if item in ("Gag reflex interfering with dental care", "Ineffective local anesthesia", "Long appointments for dental care") else "contraindication ") + item.lower(),
        counts=[[a, 90 - a], [b, 36 - b]], reported_p="P < 0.05" if sig else "", reported_significant="" if sig else "false",
        data_source="table 2, derived (cases printed; non-cases = group size minus cases)", reconstruction_note="non-cases = group size (90, 36) minus cases",
        notes="only significance marks (*** P < 0.05) printed; no mark read as not significant")
_m4 = ("The Chi-square test was used to compare the two clusters in regard to the other independent variables (gender, region of practice, equipment acquisition, RA practice, and frequency of RA practice). | *Chi-Square test and Student’s t-test.", "methods|table footnote")
for short, name, c, p in [("op_sex", "gender (female / male)", [[30, 47], [25, 18]], "0.04"), ("op_region", "region of practice (Southeast or South / Midwest, North or Northeast)", [[42, 55], [13, 10]], "0.36"),
                          ("op_equip", "equipment acquisition (yes / no)", [[37, 47], [17, 18]], "0.65"), ("op_ra", "RA practice (yes / no)", [[31, 55], [23, 10]], "<0.01"),
                          ("op_freq", "frequency of RA practice (low / high)", [[50, 40], [5, 23]], "<0.001")]:
    new(d, "dentsport_h-daher_" + short, test_reported="chi-square, dentists' opinion cluster (less / more favorable) by " + name, counts=c, reported_p=p,
        data_source="table 4, exact", notes="rows: levels of the variable; columns: less favorable / more favorable", q=_m4[0], loc=_m4[1])
UNCAP[d] = "capped at 6 of 14 tests in table 2; the 8 other tests of table 2 and the 5 chi-square tests of table 4 added"

# 2 Liu 2012
d = "10.1186/1472-6831-12-2"
Q[d] = ("Chi-square test was used to compare the constituent ratio about fairly often and very often of people reporting social impact items and gender in each group.", "methods")
_fq = ("Chi-square test was used to compare the constituent ratio about fairly often and very often of people reporting social impact items and gender in each group. | Fisher's exact test: All other p-values refer to Chi-square test.", "methods|table footnote")
for r in table(d, "Table 3")[3:]:
    if len(r) < 4 or "/" not in r[1]:
        continue
    item = r[0]
    a = [int(x) for x in re.findall(r"\d+", r[1].split("(")[0])]
    b = [int(x) for x in re.findall(r"\d+", r[2].split("(")[0])]
    fisher = r[3].strip().endswith("a")
    short = re.sub(r"[^a-z]", "", item.lower())[:10]
    new(d, "dentsport_h-liu_t3" + short, test_reported=("Fisher's exact test" if fisher else "chi-square") + ", OHIP-14 negative impact (fairly / very often) '%s', all OMD (n=538) vs healthy subjects (n=85)" % item,
        method_reported="exact" if fisher else "asymptotic", exact_stat="prob" if fisher else "chisq",
        counts=[[a[0], a[1] - a[0]], [b[0], b[1] - b[0]]], reported_p=r[3].strip().rstrip("a"), data_source="table 3, derived (n/N printed; second column = N minus n)",
        reconstruction_note="no impact = N minus n", notes="rows: OMD / healthy; columns: impact / no impact" + ("; p marked 'a' = Fisher's exact test" if fisher else ""),
        q=_fq[0], loc=_fq[1])
new(d, "dentsport_h-liu_any", test_reported="chi-square, at least one oral negative impact (OHIP-14), all OMD (n=538) vs healthy subjects (n=85)", counts=[[304, 234], [11, 74]],
    reported_p="< 0.001", data_source="rebuilt from text percentages (56.51% of 538, 12.94% of 85)", reconstruction_note="304/538 = 56.51%, 11/85 = 12.94%; unique integers",
    notes="rows: OMD / healthy; columns: at least one impact / none", q="56.51% of the OMD patients and 12.94% of the HS reported at least one oral negative impact (p < 0.001, Chi", loc="abstract")
UNCAP[d] = "capped at 6; the 21 tests of table 3 (chi-square, or Fisher when marked 'a') and the text test 'at least one negative impact' added"

# 3 Ziebolz 2012
d = "10.1186/1472-6831-12-17"
Q[d] = ("Chi-square test was used for dichotomous data. | Chi-square test", "methods|table header")
for short, name, a, b in [("caries", "caries", 19, 28), ("perio", "periodontitis", 5, 0), ("other", "other", 2, 3), ("unknown", "unknown", 11, 9), ("various", "various reasons", 13, 13)]:
    new(d, "dentsport_h-zieb_subj_" + short, test_reported="chi-square, subjects with tooth loss due to %s, ACS group (n=33) vs healthy (n=33)" % name,
        counts=[[a, 33 - a], [b, 33 - b]], reported_p="n.s.", reported_significant="false", data_source="table 2, derived (subjects printed; others = 33 minus subjects)",
        reconstruction_note="others = group size (33) minus subjects", notes="p printed only as n.s. (p > 0.05); a subject can have more than one reason")
UNCAP[d] = ("not capped (3 counts rows, 1 sizes row); the 5 subject-level tests of the reasons for tooth loss (table 2, n.s.) added. Not added: the tooth-level tests "
            "(number of lost teeth, all / maxilla / mandible): the table of the test (teeth lost vs teeth present) is not printed")

# 4 O'Donnell 2010
d = "10.1186/1472-6955-9-2"
Q[d] = ("Fisher's Exact test was used to examine associations between dichotomous variables [22]. | Fisher's Exact test, p value", "methods|table header")
Q["dentsport_h-odon_training"] = ("Fisher's Exact test was used to examine associations between dichotomous variables [22]. | compared with 85 (92.4%) of non-isolated nurses (Fisher's Exac", "methods|results text")
Q["dentsport_h-odon_text_fisher"] = ("Fisher's Exact test was used to examine associations between dichotomous variables [22]. | (75.0% of isolated vs 54.3% of non-isolated: Fisher's Exact test, p = 0.038)", "methods|results text")
_done = {"Assisting with minor surgery", "Childhood immunizations", "Clinical leadership & managing other staff", "Telephone triage", "Treating minor illness"}
for r in table(d, "Table 4")[1:]:
    if r[0] in _done or "/" not in r[1]:
        continue
    a = [int(x) for x in re.findall(r"\d+", r[1].split("(")[0])]
    b = [int(x) for x in re.findall(r"\d+", r[2].split("(")[0])]
    short = re.sub(r"[^a-z]", "", r[0].lower())[:9]
    new(d, "dentsport_h-odon_" + short, test_reported="Fisher's exact test, would like more training in %s, isolated vs non-isolated nurses" % r[0].lower(),
        counts=[[a[0], a[1] - a[0]], [b[0], b[1] - b[0]]], reported_p=r[3].strip(), data_source="table 4, derived (yes/total printed; no = total minus yes)",
        reconstruction_note="no = total minus yes", notes="rows: isolated / non-isolated; columns: yes / no")
UNCAP[d] = "capped at 6; the 13 other Fisher tests of table 4 added; the 9 text tests with % only stay in the sizes row (n_tests_same_size = 9)"

# 5 Peeters 2010
d = "10.1186/1472-6955-9-9"
Q[d] = ("Chi-square tests were used to assess the relationships between characteristics of the caregivers (spouses, sons/daughters, sons/daughters in-law) and support needs on one hand | *Differences between the scores of 'spouses' and 'sons/daughters (in-law)'versus differences between 'living at home' and 'living in a nursing home or home for the elderly' are statistically significant (Chi-square test, p < 0.05).", "methods|table footnote")
Q["dentsport_h-peet_needs"] = ("55.9% of these informal caregivers have one or more kinds of need for additional professional support (chi-square; p = 0.000).", "results text")
_k = 0
for r in table(d, "Table 3")[1:]:
    if len(r) < 7 or not re.match(r"^\d", r[1]):
        continue
    _k += 1
    for side, (c1, c2, cp, n1, n2, lab) in (("sp", (1, 2, 3, 490, 372, "spouses (N=490) vs sons/daughters in law (n=372)")), ("home", (4, 5, 7, 631, 299, "living at home (n=631) vs nursing home (n=299)"))):
        if (_k <= 2) or (_k == 3 and side == "sp"):
            continue  # old rows
        p = r[cp].strip() if len(r) > cp else ""
        if not p:
            continue
        a, b = num(r[c1]), num(r[c2])
        new(d, "dentsport_h-peet_%s%d" % (side, _k), test_reported="chi-square, need: '%s', %s" % (r[0], lab), counts=[[a, n1 - a], [b, n2 - b]],
            reported_p=p.rstrip("*"), data_source="table 3, derived (yes printed; no = group n minus yes)", reconstruction_note="no = group n minus yes",
            notes="rows: groups; columns: yes / no" + ("; marked * (p < 0.05)" if p.endswith("*") else ""))
UNCAP[d] = "capped at 6; the 21 other chi-square tests of table 3 added"

# 6 Bilge Gulsum 2014
d = "10.1590/1678-775720140110"
Q[d] = ("The CBCT images used to assess the technical quality of root canal fillings were analyzed using the chi-square test (p<0.05). | Chi-square P values", "methods|table header")
_rb = dict(data_source="rebuilt: table 1 (teeth with the feature per group; totals 238 AP, 284 healthy)", reconstruction_note="other teeth = group total (238 AP, 284 healthy) minus teeth with the feature")
for short, name, a, b, p in [("rootfr", "root fracture", 1, 1, "0.704"), ("resorp", "apical resorption", 69, 8, "0.000"), ("lesion", "apical lesion", 74, 2, "0.000"), ("furc", "furcation lesion", 1, 0, "0.456")]:
    new(d, "dentsport_h-bilge_" + short, test_reported="chi-square, apical periodontitis vs healthy, %s vs other teeth" % name, counts=[[a, 238 - a], [b, 284 - b]], reported_p=p,
        notes="rows: apical periodontitis / healthy; columns: feature / other teeth" + ("; healthy cell printed '-' (read as 0)" if b == 0 else ""), **_rb)
new(d, "dentsport_h-bilge_coronal", test_reported="chi-square, apical periodontitis vs healthy, restoration vs crowned", counts=[[156, 82], [167, 117]], reported_p="0.06",
    data_source="table 1, exact", notes="rows: apical periodontitis / healthy; columns: restoration / crowned")
UNCAP[d] = "capped at 6 (+1 sizes row); the 5 other tests of table 1 added (root fracture, apical resorption, apical lesion, furcation lesion, coronal structure)"

# 7 Pithon 2014
d = "10.1590/1678-775720140003"
_qf = ("In cases in which the expected frequency was less than five (n=5), Fisher's exact test was used. | Exact Fisher Test", "methods|table footnote")
_qc = ("The frequencies of the responses given by the evaluators were compared by means of the Chi-square test. | †Chi-square", "methods|table footnote")
for r in OLDBYDOI[d]:
    Q[r["id"]] = _qf if "Fisher" in r["test_reported"] else _qc
_rows = table(d, "Table 3")
_img, _blk, _cur = 0, None, None
_blocks = []
for r in _rows[2:]:
    if len(r) < 2:
        continue
    if r[0].startswith("Image"):
        pass
    lab = r[1].strip()
    if lab in ("Perceive differences", "Photo I like the most*", "Photo I like the least*"):
        if lab == "Perceive differences":
            _img += 1
        _cur = {"img": _img, "kind": lab, "rows": [], "p": ""}
        _blocks.append(_cur)
        continue
    if _cur is not None and len(r) >= 5 and re.match(r"^\d", r[2]):
        _cur["rows"].append([num(r[2]), num(r[3]), num(r[4])])
        if len(r) > 5 and r[5].strip():
            _cur["p"] = r[5].strip()
for b in _blocks:
    if b["img"] <= 2:
        continue
    fisher = b["p"].endswith("‡")
    kind = {"Perceive differences": "perc", "Photo I like the most*": "most", "Photo I like the least*": "least"}[b["kind"]]
    what = {"perc": "perceive differences (yes/no)", "most": "photo liked most (A, B, C)", "least": "photo liked least (A, B, C)"}[kind]
    new(d, "dentsport_h-pith_i%d_%s" % (b["img"], kind), test_family="contingency_2xk" if kind == "perc" else "contingency_rxc",
        test_reported="%s, image %d %s by evaluator facial type" % ("Fisher's exact test" if fisher else "chi-square", b["img"], what),
        method_reported="exact" if fisher else "asymptotic", exact_stat="prob" if fisher else "chisq",
        counts=b["rows"], reported_p=b["p"].rstrip("‡†"), data_source="table 3, exact",
        notes="rows: answers; columns: brachyfacial, mesofacial, dolichofacial; '%s' after p" % ("‡ = Exact Fisher Test" if fisher else "† = Chi-square"),
        q=(_qf if fisher else _qc)[0], loc=(_qf if fisher else _qc)[1])
UNCAP[d] = "capped at 6 of 15 tests in table 3; the 9 tests of images 3-5 added"

# 8 do Amaral 2014
Q["10.1590/1678-775720130529"] = ("Chi-square and Student's t test were used to compare the characteristics between the sub-sample and the reference population. | *Chi-square test.", "methods|table footnote")
# 9 Luomajoki 2008
d = "10.1186/1471-2474-9-170"
Q[d] = ("The Mann-Whitney U test was used for ordinal and the chi square test for nominal variables. | \" Chi square test for nominal data.", "methods|table footnote")
new(d, "dentsport_h-luom_othmsk", test_reported="chi-square, other musculoskeletal problems (yes/no), LBP patients (N=108) vs healthy controls (N=102)", counts=[[38, 70], [37, 65]], reported_p="0.87",
    data_source="table 2, derived (yes printed; no = group N minus yes)", reconstruction_note="no = group N minus yes", notes="rows: LBP / controls; columns: yes / no")
UNCAP[d] = "capped at 6; the 7th chi-square test of table 2 (other musculoskeletal problems) added; female vs male repeats the male test (same p)"

# 10 Steel 2018
d = "10.1186/s12998-018-0204-0"
Q["dentsport_h-steel_gender"] = ("Representativeness of respondents was determined by chi square tests comparing respondent demographics (gender and geographical location) with data from the Osteopathy Board of Australia [13].", "methods")
Q["dentsport_h-steel_state"] = Q["dentsport_h-steel_gender"]
Q["dentsport_h-steel_load"] = ("Chi square tests were applied to examine the relationship between categorical variables of interest such as locality, hours worked per week, income and perception of patient load.", "methods")
Q["dentsport_h-steel_income"] = Q["dentsport_h-steel_load"]
# 11 Lee 2018
d = "10.1186/s12998-018-0175-1"
Q[d] = ("To explore relationships with variables of interest cross tabulations with Pearson’s Chi square were employed.", "methods")
Q["dentsport_h-lee_advice"] = ("male chiropractors were less likely to do so (33%) compared to 46% for females (X2 6.04, p = 0.014).", "results text")
UNCAP[d] = "not capped; table 1 also prints a p per category row (NS / P < 0.01), including 6 practice-type rows; the table of these per-row tests is not stated; not added (unclear)"
# 12 Quarshie 2019
d = "10.1002/nop2.271"
Q[d] = ("The chi‐square (χ 2) test was used to examine possible relationships between the specified categorical explanatory variables and suicidal behaviour risk; | Fisher's exact test was used where a cell expected frequency was less than five counts (Agresti, 2002;", "methods|methods")
for short, name, c, x2, p in [("year", "year of study (3)", [[76, 109, 94], [6, 12, 8]], "0.52", "0.77"), ("prog", "programme of study (3)", [[144, 77, 58], [16, 6, 4]], "0.97", "0.62"),
                              ("resid", "school residential status", [[235, 44], [22, 4]], "0.003", "1.00"), ("truan", "truancy (<=5 days / >5 days)", [[263, 15], [25, 1]], "0.114", "1.00")]:
    new(d, "dentsport_h-quar_" + short, test_reported="chi-square (methods: Fisher's exact test where expected count < 5), suicidal behaviour risk (low/high) by " + name,
        counts=c, reported_statistic="chi2 = " + x2, reported_p=p, data_source="table 2, exact", notes="rows: low / high risk; columns: levels of the variable")
UNCAP[d] = "capped at 6 of 10 tests in table 2; the 4 other tests added"

# 13 Lechner 2019
d = "10.1002/nop2.204"
Q[d] = ("Chi‐square tests were applied to analyse whether there were statistical significant differences between nursing homes and hospitals regarding skincare‐dependent participants with dry skin. | Chi‐square test.", "methods|table footnote")
_t2 = table(d, "Table 2")[1:]
_site = ""
_k = 0
for r in _t2:
    if r[0].startswith("Dry skin"):
        _site = r[0].replace("Dry skin ", "").replace(" (N, %)", "")
        name = "dry skin " + _site
    else:
        name = ("mild" if r[0].startswith("Mild") else "moderate-to-severe") + " dry skin " + _site
    _k += 1
    if _k <= 6:
        continue
    a, b = num(r[1]), num(r[2])
    _sid = {"face": "face", "trunk": "trunk", "arms and hands": "arms", "legs and feet": "legs"}[_site]
    _sev = "" if name.startswith("dry") else ("_mild" if name.startswith("mild") else "_mod")
    new(d, "dentsport_h-lech_" + _sid + _sev, test_reported="chi-square, skincare-dependent participants, nursing homes (N=1428) vs hospitals (N=533): " + name,
        counts=[[a, 1428 - a], [b, 533 - b]], reported_p=r[3], data_source="table 2, derived (cases printed; others = N minus cases)", reconstruction_note="others = N minus cases",
        notes="rows: nursing homes / hospitals; columns: dry skin / not; missing severity data (table footnote) are counted in 'others'")
_q34 = ("Differences between skin dryness levels and the application of leave‐on products were tested by performing chi‐square tests regarding each body site. | Chi‐square test.", "methods|table footnote")
for tab, setting in (("Table 3", "nursing home residents"), ("Table 4", "hospital patients")):
    for r in table(d, tab)[1:]:
        if len(r) < 8:
            continue
        site = r[0].replace("Leave‐on product ", "").replace(" (N, %)", "")
        a = [num(r[1]), num(r[3]), num(r[5])]
        n = [num(r[2]), num(r[4]), num(r[6])]
        new(d, "dentsport_h-lech_lo_%s_%s" % ("nh" if tab == "Table 3" else "hosp", re.sub(r"[^a-z]", "", site)[:8]),
            test_reported="chi-square, leave-on product applied (yes/no) by skin dryness level (ODS 0, ODS 1, ODS 2-4), %s, %s" % (setting, site),
            counts=[a, [x - y for x, y in zip(n, a)]], reported_p=r[7], data_source="%s, derived (n and N printed per level; no = N minus n)" % tab.lower(),
            reconstruction_note="no = N minus n", notes="rows: yes / no; columns: ODS 0, ODS 1, ODS 2-4", q=_q34[0], loc=_q34[1])
UNCAP[d] = "capped at 6 of 13 tests in table 2; the 7 other tests of table 2 and the 8 chi-square tests of tables 3-4 (2 x 3) added"

# 14 Wen 2021
d = "10.1186/s13102-021-00268-2"
Q[d] = ("The prevalence of normal, borderline and abnormal ECG changes was presented, and chi-square tests were applied to compare prevalence rates between the male and female runners. | *: p value of chi-square test between men and women", "methods|table footnote")
_old = {"Sinus bradycardia", "Sinus arrhythmia", "Left ventricular high voltage", "Right ventricular high voltage", "Early Repolarization/ ST segment elevation", "1° AVB"}
for tab in ("Table 2", "Table 4", "Table 5"):
    for r in table(d, tab)[2:]:
        if len(r) < 5 or not r[4].strip() or r[0] in _old and tab == "Table 2":
            continue
        a, b = num(r[1]), num(r[2])
        short = re.sub(r"[^a-z0-9]", "", r[0].lower())[:10]
        new(d, "dentsport_h-wen_t%s_%s" % (tab[-1], short), test_reported="chi-square, %s, men (n=9897) vs women (n=3182)" % r[0].replace("1°", "first-degree"),
            counts=[[a, 9897 - a], [b, 3182 - b]], reported_p=r[4].strip(), data_source="%s, derived (cases printed; others = n minus cases)" % tab.lower(),
            reconstruction_note="others = group n minus cases", notes="rows: men / women; columns: finding / no finding" + ("; 'any of the above' pools the rows of the table" if r[0].startswith("Any") else ""))
UNCAP[d] = "capped at 6 of 9 tests in table 2; the 3 other tests of table 2 and the 10 tests with a p in tables 4-5 added (rows without p not added)"

# 15 Almohammadi 2021
d = "10.1186/s13102-021-00345-6"
Q[d] = ("Pearson Chi Squared Test was used to examine if there was a difference in the distribution of categorical variables for the populations (i.e. age group and education group) when using AAS and supplements.", "methods")

# 16 Montuori 2021: Table 1
d = "10.1186/s13102-021-00378-x"
Q[d] = ("Descriptive statistics of the study variables were performed using T-test, Chi-square and Fisher's exact test statistics, as appropriate. | §Chi square Test/ Fisher's exact Test", "methods|table footnote")
_nt = "test per row not stated (chi-square or Fisher's exact, as appropriate)"
for short, name, c, p in [("hor_emp", "employment (3) by hormone use (no/yes)", [[20, 28, 21], [12, 14, 12]], "0.926"),
                          ("sex_emp", "employment (3) by sex (M/F)", [[18, 31, 24], [14, 11, 9]], "0.220"),
                          ("sup_reason", "reason for bodybuilding (other / improve body look) by supplement use (no/yes)", [[10, 10], [32, 55]], "0.275"),
                          ("hor_reason", "reason for bodybuilding by hormone use (no/yes)", [[26, 43], [16, 22]], "0.654"),
                          ("sex_reason", "reason for bodybuilding by sex (M/F)", [[26, 47], [16, 18]], "0.259"),
                          ("sup_freq", "frequency of bodybuilding (seldom / frequent) by supplement use (no/yes)", [[3, 17], [21, 66]], "0.377"),
                          ("hor_freq", "frequency of bodybuilding by hormone use (no/yes)", [[15, 54], [9, 29]], "0.817"),
                          ("sex_freq", "frequency of bodybuilding by sex (M/F)", [[12, 61], [12, 22]], "0.029"),
                          ("sup_dur", "duration of bodybuilding (3) by supplement use (no/yes)", [[2, 9, 9], [10, 45, 32]], "0.793"),
                          ("hor_dur", "duration of bodybuilding (3) by hormone use (no/yes)", [[8, 38, 23], [4, 16, 18]], "0.350"),
                          ("sex_dur", "duration of bodybuilding (3) by sex (M/F)", [[5, 38, 30], [7, 16, 11]], "0.106"),
                          ("sup_hor", "hormone use (yes/no) by supplement use (no/yes)", [[1, 19], [37, 50]], "0.002")]:
    new(d, "dentsport_h-mont_" + short, test_reported="chi-square test / Fisher's exact test (as appropriate, not stated per test), " + name, counts=c, reported_p=p,
        data_source="table 1, exact" + (", derived (users printed; non-users = column n minus users)" if short == "sup_hor" else ""),
        notes="rows: groups of the column variable; columns: levels; " + _nt + ("; the sex column of 'other reason' prints 53.62% for 26 of 73 (35.6%)" if short == "sex_reason" else "")
              + ("; the same table is printed again in the 'Supplements' row (hormone no/yes columns, p 0.002)" if short == "sup_hor" else ""))
UNCAP[d] = "capped at 6 of 21 tests in table 1; 12 more tests added; 3 rows of table 1 repeat a recorded table (hormones by sex, supplements by sex, supplements by hormones) and are not added"

# 17 Cossio-Bolanos 2015
d = "10.3390/ijerph121012082"
Q[d] = ("Chi-squared analysis was used to verify the relationship between nutritional categories (weight for age and height for age).", "methods")
Q["dentsport_h-coss_wfa_sex"] = ("Chi-squared analysis was used to verify the relationship between nutritional categories (weight for age and height for age). | Chi-square test for Weight for age 0.909, 2df (degrees of freedom), p = 0.60347;", "methods|table footnote")
Q["dentsport_h-coss_hfa_sex"] = ("Chi-squared analysis was used to verify the relationship between nutritional categories (weight for age and height for age). | Chi-square test for Height for age 9.94, 1df (degrees of freedom) ( p = 0.0016.", "methods|table footnote")
for _i in ("m", "f", "both"):
    Q["dentsport_h-coss_" + _i] = ("Chi-squared analysis was used to verify the relationship between nutritional categories (weight for age and height for age). | Chi-square test for males 26.80, 2df; for females 10.90, df, and both sexes 31.08, 2df.", "methods|table footnote")

# 18 Capella 2017
d = "10.7717/peerj.3660"
Q[d] = ("Differences in sociodemographic and clinical variables between groups were explored with the Mann–Whitney U test (U) or with the Chi Square test (χ2) for categorical variables.", "methods")
_rb = dict(data_source="rebuilt: table 2 (percentages of N = 60 and N = 62)", reconstruction_note="counts = percentage x group N, rounded (each rounding is unique)")
for short, name, a, b, st, sig in [("cannabis", "cannabis use", 36, 17, "13.173***", "true"), ("halluc", "hallucinogen use", 14, 6, "4.149*", "true"),
                                   ("opioid", "opioid use", 10, 8, "0.343", "false"), ("sedat", "sedative use", 3, 2, "0.244", "false"),
                                   ("regimen", "treatment regimen (residential / ambulatory)", 44, 32, "6.124*", "true")]:
    new(d, "dentsport_h-cap_" + short, test_reported="chi-square, %s by onset group" % name, counts=[[a, 60 - a], [b, 62 - b]],
        reported_statistic="χ2(1) = " + st, reported_p="", reported_significant=sig, notes="rows: OSU<=16 / OSU>=17; columns: yes / no; only stars printed (* p < .05, *** p < .001)", **_rb)
UNCAP[d] = ("capped at 6; 5 more chi-square tests of table 2 added (rebuilt from %). Not added: past treatment for SUD (the % do not fit N = 60 / 62: missing answers); "
            "the Mann-Whitney U tests on single categories of consumption pattern and relapses (the test layout is not clear)")

# 19 Islam 2019
d = "10.3390/ijerph16193540"
Q[d] = ("p values were calculated for the continuous and categorical variables using the Mann-Whitney U test and chi-squared test, respectively. | 2 chi-squared test.", "methods|table footnote")
_g = (492, 246)
for short, name, c, p in [("alcohol", "daily alcohol drinking", [[104, 388], [26, 220]], "<0.001"), ("overtime", "monthly overtime work >= 40 h", [[145, 347], [42, 204]], "<0.001"),
                          ("worker", "worker type (skilled / office)", [[245, 247], [89, 157]], "<0.001"),
                          ("stress", "stress type (low / high stress-high coping / high stress-low coping)", [[431, 17, 44], [219, 21, 6]], "<0.001")]:
    new(d, "dentsport_h-isl_" + short, test_reported="chi-squared test, periodontitis (n=492) vs non-periodontitis (n=246): " + name, counts=c, reported_p=p,
        data_source="table 2, " + ("derived (yes printed; no = group n minus yes)" if short in ("alcohol", "overtime") else "exact"),
        reconstruction_note="no = group n minus yes" if short in ("alcohol", "overtime") else "", notes="rows: periodontitis / non-periodontitis")
UNCAP[d] = "capped at 6 of 10 chi-square tests in table 2; the 4 other tests added"

# 20 Saczuk 2019: tables 6-7
d = "10.3390/ijerph16173193"
_m = "If theoretical numbers were less than 5, then the Yates amendment was taken into account, and if smaller than 3, Fisher’s exact test was used and there was no chi-square, only p."
Q[d] = (_m, "methods")
_tr = "chi-square (Yates correction when expected < 5; Fisher's exact test when expected < 3)"


def _n(x):
    x = x.strip()
    return 0 if x in ("-", "") else num(x)


def _row(idname, label, a, na, b, nb, chi, p, tab, rows_lab):
    fisher = chi.strip() == "-"
    new(d, idname, test_reported=_tr + ", " + label, counts=[[a, na - a], [b, nb - b]],
        method_reported="exact" if fisher else "unspecified", exact_stat="prob" if fisher else "chisq",
        reported_statistic="" if fisher else "chi2 = " + chi.strip(), reported_p=p.strip(),
        data_source="%s, derived (chosen printed; others = group n minus chosen; '-' read as 0)" % tab, reconstruction_note="others = group n minus chosen",
        notes="rows: %s; columns: chosen / not chosen; %s" % (rows_lab, "no chi-square printed (only p): Fisher's exact test by the rule of the methods" if fisher else "chi-square printed; Yates correction or not is not stated per test"))


_done6 = {"Active coping", "Planning", "Positive Reframing"}
for r in table(d, "Table 6")[3:]:
    if r[0] in _done6 or len(r) < 7:
        continue
    _row("dentsport_h-sacz_t6_" + re.sub(r"[^a-z]", "", r[0].lower())[:10], "Brief-COPE %s chosen, bruxism (n=35) vs control (n=25)" % r[0].lower(),
         _n(r[1]), 35, _n(r[3]), 25, r[5], r[6], "table 6", "bruxism / control")
for r in table(d, "Table 7")[3:]:
    if len(r) < 13:
        continue
    short = re.sub(r"[^a-z]", "", r[0].lower())[:10]
    if r[6].strip() not in ("-", ""):
        _row("dentsport_h-sacz_t7s_" + short, "Brief-COPE %s chosen, men (n=12) vs women (n=23), study group" % r[0].lower(),
             _n(r[1]), 12, _n(r[3]), 23, r[5], r[6], "table 7", "men / women (study group)")
    if r[12].strip() not in ("-", ""):
        _row("dentsport_h-sacz_t7c_" + short, "Brief-COPE %s chosen, men (n=5) vs women (n=20), control group" % r[0].lower(),
             _n(r[7]), 5, _n(r[9]), 20, r[11], r[12], "table 7", "men / women (control group)")
UNCAP[d] = "capped at 6; the 11 other tests of table 6 and the 21 tests with a p in table 7 added; group sizes of table 7 (study: 12 men, 23 women; control: 5 men, 20 women) from the % printed"

# 21 Awojobi 2012
Q["dentsport_h-awojobi_borough"] = ("Chi square tests indicated that there were no significant variations between participants recruited from the two boroughs apart from respondents from the Southwark practice being more likely to be under 40 years of age (69.5%) compared to those recruited from the Lewisham practice (30.5%) (X2 = 7.281, p= 0.007).", "results text")
# 22 Rosen 2010
Q["dentsport_h-rosen_gender"] = ("Gender was analyzed by Fisher's exact test and mean age by t-test. | but there was no significant difference in gender (p = 0.1282, Fisher's exact test).", "methods|results text")
Q["dentsport_h-rosen_specialty"] = ("Significant differences between the group with (n = 46) and the group without (n = 252) persisting discomfort at three months were calculated by Chi square test with two degrees of freedom. | (p = 0.7756, Chi square test with two degrees of freedom).", "methods|results text")

# 23 Bowen 2011
Q["dentsport_h-bowen_rahc"] = ("Chi-square (χ2) analyses were used to determine differences within location of peak pressures between RA and healthy participants at baseline | (left χ2 = 0.185, df = 1, p = 0.185 or right feet χ2 = 0.004, df = 1, p = 0.947).", "methods|results text")
Q["dentsport_h-bowen_time"] = ("When the locations of peak pressures were analysed for the RA participants at baseline and twelve months significant differences were found for both left (χ2 = 12.063, df = 1, p = 0.001) and right feet (χ2 = 4.627, df = 1, p = 0.031).", "results text")
# 24 Liu 2015
Q["dentsport_h-liu_mers"] = ("A chi-square test was performed to examine the differences in educational background and MERS-related knowledge, diagnosis, and prevention between different major groups among medical students.", "methods")
# 25 Fijan 2019
d = "10.3390/ijerph16173128"
Q["dentsport_h-fij_selfev_sex"] = ("The Mann–Whitney U test and its extension, the Kruskal–Wallis H test, were used to compare the self-evaluation of the knowledge of probiotics by sex and among different groups of health professionals. | (U = 83263.0; p = 0.134)", "methods|results text")
Q["dentsport_h-fij_def_group"] = ("Proportions were compared by using the χ2 statistic. | The knowledge of the right definition of probiotics was statistically different among the various groups of health professionals (χ2 = 17.645; p = 0.003).", "methods|results text")
Q["dentsport_h-fij_def_sex"] = ("Proportions were compared by using the χ2 statistic. | more female (83.6%) than male (76.8%) respondents chose the correct answer to a statistically significant degree (χ2 = 4.853; p = 0.028).", "methods|results text")
Q["dentsport_h-fij_sb_sex"] = ("Proportions were compared by using the χ2 statistic. | The familiarity with species of microbes that contained probiotic strains was statistically different by sex only for the fungi Saccharomyces boulardii (χ2 = 21.650; p < 0.001).", "methods|results text")
Q["dentsport_h-fij_when_group"] = ("Proportions were compared by using the χ2 statistic. | Knowledge about when best to take probiotics differed significantly between professional groups (χ2 = 28.375; p < 0.001).", "methods|results text")
Q["dentsport_h-fij_use_sex"] = ("Proportions were compared by using the χ2 statistic. | The difference was statistically significant (χ2 = 8.319; p = 0.004).", "methods|results text")
UNCAP[d] = "6 sizes rows; the paper reports these 6 tests on counts (plus a Kruskal-Wallis test with 6 groups, out of scope); no rows added"
