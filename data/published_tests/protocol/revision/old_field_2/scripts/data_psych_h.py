# psych_h: quotes for old rows and new rows (part old_field_2)

# 1 Gangemi 2019
d = "10.3389/fpsyg.2019.02335"
Q["psych_h-gangemi19_t3a"] = ("Fisher–Yates exact test: p < 0.05, η2 = 0.05", "results text")
Q["psych_h-gangemi19_t3b"] = ("Fisher–Yates exact test: p > 0.5", "results text")
Q["psych_h-gangemi19_t5a"] = ("Fisher–Yates exact test: p < 0.05, η2 = 0.04", "results text")
Q["psych_h-gangemi19_t5b"] = ("Fisher–Yates exact test: p > 0.5", "results text")

# 2 Roberts 2018: 90 Mann-Whitney tests (Tables 1-3), counts in Tables 4A-6C
d = "10.3389/fpsyg.2018.01642"
Q[d] = ("The Mann–Whitney U-test was used in this study to compare the responses within the independent samples (male/female; downhill/non-downhill; 35 years or under/36 years or over). | Asymp. Sig. (2-tailed)",
        "methods|table header")
_items = {  # name in Tables 1-3 -> (count table, name in the count table, short id)
    "I participated in MTB as a child": ("Table 4A", "I participated in MTB as a child", "child"),
    "Level": ("Table 4A", "Level", "level"),
    "Length of time participating": ("Table 4A", "Length of time as participant", "length"),
    "Frequency of participation (winter)": ("Table 5 ", "Riding frequency in Winter season", "winter"),
    "Frequency of participation (summer)": ("Table 5 ", "Riding frequency in Summer season", "summer"),
    "Perceived risk in personal participation": ("Table 5B", "Perceived risk in personal participation", "risk"),
    "I participate in MTB for the adrenaline rush": ("Table 5B", "I participate in MTB because it gives me an adrenaline rush", "adren"),
    "I enjoy the risk inherent in MTB": ("Table 4B", "I enjoy the element of risk or danger inherent in mountain biking", "enjoyrisk"),
    "I am not a risk taker": ("Table 4B", "I do not consider myself to be a risk taker", "notrisk"),
    "I like appearing adventurous to others": ("Table 4B", "I want others to see me as an adventurous person", "advothers"),
    "MTB encourages me to explore my local countryside": ("Table 6A", "Mountain biking has made me more likely to explore my local countryside", "explore"),
    "I love being outdoors": ("Table 6A", "I love being outdoors", "outdoors"),
    "MTB allows me to feel more connected to nature and the world around me": ("Table 6A", "Mountain biking makes me feel more connected to nature & the world around me", "nature"),
    "Being outdoors helps me to de-stress": ("Table 6A", "Being outdoors helps me to de-stress", "outdestress"),
    "If the weather in bad, I don't go riding": ("Table 6A", "If the weather is bad, I won't go riding", "weather"),
    "When I ride, my everyday worries fade away": ("Table 6B", "When I ride my everyday worries fade away", "worries"),
    "I spend time practicing skills": ("Table 5C", "I regularly spend time learning/practicing technical skills", "skills"),
    "I ride more casually": ("Table 5C", "I do not concentrate on technical skills; I ride more casually", "casual"),
    "I enjoy bike maintenance": ("Table 5C", "I enjoy the Bike maintenance of this activity", "maint"),
    "MTB is part of my identity": ("Table 4B", "Mountain biking is part of my identity", "identity"),
    "I suffer from mild mental health problems and use MTB as a coping strategy": ("Table 6C", "I suffer from mild mental health problems", "mildmh"),
    "I suffer from severe/enduring mental health problems and use MTB as a coping strategy": ("Table 6C", "I suffer from severe/enduring mental health problems", "severemh"),
    "I would find it very depressing if I could no longer ride due to illness or injury": ("Table 6B", "I would find it depressing if could no longer ride", "depress"),
    "MTB is something I do to de-stress": ("Table 6B", "Mountain biking is something I do to de -stress", "destress"),
    "MTB helps me to deal with negative thoughts and feelings": ("Table 6B", "Mountain biking helps me to deal with negative thoughts or feelings", "negthought"),
    "MTB makes me feel good about myself": ("Table 6B", "Participating in mountain biking makes me feel good about who I am", "feelgood"),
}


def _counts_block(tab, name):
    rows = table(d, tab)
    out, on = [], False
    for r in rows:
        if r[0]:
            on = r[0].startswith(name)
        if on and len(r) >= 16 and r[1] and r[1] != "Total":
            out.append(r)
    if not out:
        raise KeyError(name)
    return out


_splits = [("Table 1 Results", "male vs female", (8, 10), "m", "Male, Female"),
           ("Table 2 Results", "younger (<= 35) vs older (> 35) riders", (12, 14), "y", "Younger, Older"),
           ("Table 3 Results", "downhill vs non-downhill riders", (4, 6), "dh", "DH, Non-DH")]
_old = {r["test_reported"] for r in OLDBYDOI[d]}
for tlabel, split, (c1, c2), sid, colnames in _splits:
    for r in table(d, tlabel)[1:]:
        item = r[0].rstrip(".")
        if item not in _items:
            continue
        tab, cname, short = _items[item]
        if sid == "m" and short in ("child", "level", "length", "winter", "summer", "risk"):
            continue  # old rows
        blk = _counts_block(tab, cname)
        levels = [b[1] for b in blk]
        cnt = [[num(b[c1]) for b in blk], [num(b[c2]) for b in blk]]
        n = sum(map(sum, cnt))
        note = "rows: %s; columns: levels in printed order (%s); Mann-Whitney n in the test table = %s" % (
            colnames.replace(", ", " / "), " / ".join(levels), r[4])
        if n != num(r[4]):
            note += "; the counts sum to %d, not %s" % (n, r[4])
        new(d, "psych_h-roberts18_%s_%s" % (sid, short), test_family="rank_ties",
            test_reported="Mann-Whitney U, '%s' (%d levels), %s" % (item, len(levels), split),
            counts=cnt, exact_stat="mwu", reported_statistic="U=%s; Z=%s" % (r[1], r[2].replace("−", "-")),
            reported_p=r[3], data_source="%s counts (%s columns); test %s" % (tab.strip(), colnames, tlabel.split(" Results")[0]),
            notes=note + "; SPSS 'Asymp. Sig. (2-tailed)'")
UNCAP[d] = ("capped at 6 (Table 1). Added every Mann-Whitney test of Tables 1-3 with per-level counts in Tables 4A-6C. "
            "Not added: age (test on age in years), riding preference (nominal levels), 'MTB fulfills my need for adventure' and "
            "'I would stop MTBing if my friends stopped' (no per-level counts printed).")

# 3 Bosse 2015
d = "10.1186/s12909-015-0286-5"
for i in ("sex", "edu", "elec"):
    Q["psych_h-bosse15_" + i] = ("Differences in group characteristics pertaining to sex, previous education in a medical profession, and completed medical electives were compared using chi-square tests. | 2χ2 test.", "methods|table footnote")
for i in ("s1", "s2", "s3"):
    Q["psych_h-bosse15_" + i] = ("ordinal data were assessed using Mann-Whitney U test (M-W-U-Test)) | 1Mann Whitney U test.", "methods|table footnote")
QNOTE[d] = "sizes rows: old rows give n_tests_same_size = 12 for the Table 2 Mann-Whitney tests; no new sizes rows added (they would count the same tests twice)"
UNCAP[d] = "sizes rows capped at 3 of 12 Mann-Whitney tests (Table 2); n_tests_same_size = 12 in the old rows already counts them; no rows added"

# 4 Sandholzer 2015
d = "10.1186/s12909-015-0377-3"
for i in ("gender", "device", "lecture", "textbook", "cert"):
    Q["psych_h-sand15_" + i] = ("Frequencies were compared using the Chi-square test.", "methods")
for i in ("s1", "s2", "s3"):
    Q["psych_h-sand15_" + i] = ("Continuous variables were compared using the Mann–Whitney U test. | *Mann Whitney U-Test", "methods|table footnote")
UNCAP[d] = "sizes rows: 3 of 15 Mann-Whitney tests kept; n_tests_same_size = 15 in the old rows already counts them; no rows added"

# 5 Parthasarathy 2019
d = "10.3352/jeehp.2019.16.23"
Q[d] = ("Differences in the mean of the total TBL-SAI score (as thresholds) according to demographic characteristics were analysed using the Pearson chi-square (χ 2 ) and/or Fisher exact tests | By Pearson chi-square or FET; The choice between χ2 and FET was made according to the data requirements.",
        "methods|table footnote")
_ex = {r["id"]: r["exact_stat"] for r in OLDBYDOI[d]}
_tn = "Pearson chi-square or Fisher exact test, total TBL-SAI score %s, %s"
_nt = "rows: %s; columns: <= threshold / > threshold; test is 'Pearson chi-square or Fisher exact test (FET), the choice made according to the data requirements'; choice for this table not stated"
new(d, "psych_h-parth19_q102", test_reported=_tn % ("<=102 vs >102", "A level/IB vs other entry qualifications"), counts=[[2, 39], [3, 26]],
    exact_stat=_ex["psych_h-parth19_g102"], reported_p="0.642", data_source="Table 4, exact", notes=_nt % "A level/IB / other qualifications")
new(d, "psych_h-parth19_qmean", test_reported=_tn % ("<=115.6 vs >115.6", "A level/IB vs other entry qualifications"), counts=[[23, 18], [16, 13]],
    exact_stat=_ex["psych_h-parth19_gmean"], reported_p="0.939", data_source="Table 4, exact", notes=_nt % "A level/IB / other qualifications")
new(d, "psych_h-parth19_d102", test_reported=_tn % ("<=102 vs >102", "biomedical science vs pharmacy"), counts=[[3, 49], [2, 16]],
    exact_stat=_ex["psych_h-parth19_g102"], reported_p="0.597", data_source="Table 4, exact", notes=_nt % "biomedical science / pharmacy")
new(d, "psych_h-parth19_dmean", test_reported=_tn % ("<=115.6 vs >115.6", "biomedical science vs pharmacy"), counts=[[27, 25], [12, 6]],
    exact_stat=_ex["psych_h-parth19_gmean"], reported_p="0.278", data_source="Table 4, exact", notes=_nt % "biomedical science / pharmacy")
UNCAP[d] = "capped at 6 of 10 tests in Table 4; the 4 remaining tests added (entry qualification, degree)"

# 6 Akhlaghi 2018
d = "10.3352/jeehp.2018.15.8"
Q[d] = ("The Fisher exact test was used when the chi-square test was not suitable. | By Fisher test.", "methods|table footnote")
Q["psych_h-akhl18_gender"] = ("By Fisher test. | Learning style preferences did not differ between male and female students according to the chi-square test (P= 0.95).", "table footnote|results text")
Q["psych_h-akhl18_gpa"] = ("No statistically significant relationship was found between GPA classification and learning style preferences based on the Fisher exact test (P=0.15) | By Fisher test.", "results text|table footnote")

# 7 Larti 2018
d = "10.3352/jeehp.2018.15.29"
Q["psych_h-larti18_sex"] = ("Based on the results of the independent t-test, the Mann-Whitney U-test, and the chi-square test, the 2 groups were non-significantly different in terms of age (P= 0.24, t= 1.17), years of study (P= 0.88, Z= 0.15), sex (P= 0.70, χ2= 0.15)", "results text")
Q["psych_h-larti18_marital"] = ("Based on the results of the independent t-test, the Mann-Whitney U-test, and the chi-square test, the 2 groups were non-significantly different ... and marital status (P= 0.36, χ2= 0.84)", "results text")
Q["psych_h-larti18_year"] = ("Based on the results of the independent t-test, the Mann-Whitney U-test, and the chi-square test, the 2 groups were non-significantly different in terms of age (P= 0.24, t= 1.17), years of study (P= 0.88, Z= 0.15)", "results text")

# 8 Madrazo 2019
d = "10.3352/jeehp.2019.16.14"
Q[d] = ("The chi-square test for independence was performed and no relationship was found between performance (high or low) on the OSCE and participation in the MOSCE as either an examinee or standardized patient (see Tables 2–4).", "results text")

# 9 Anand 2019
d = "10.3352/jeehp.2019.16.12"
Q[d] = ("The frequency of the distribution of variables between groups was compared using the chi-square test.", "methods")
new(d, "psych_h-anand19_i62", test_family="contingency_rxc", test_reported="chi-square, item 6-(2) preferred workplace (mission / tertiary / own or private hospital / others) x year of study",
    counts=[[25, 24, 26, 25, 15], [34, 32, 25, 29, 6], [9, 6, 7, 8, 3], [5, 4, 3, 2, 0]], reported_statistic="χ2=9.8, df=12", reported_p="0.639",
    data_source="Table 2, exact ('-' read as 0)", notes="rows: answers; columns: I-IV MBBS, interns")
new(d, "psych_h-anand19_i7", test_family="contingency_rxc", test_reported="chi-square, item 7 awareness and certainty of career (4 answers) x year of study",
    counts=[[51, 40, 15, 25, 7], [30, 16, 12, 16, 8], [16, 18, 33, 32, 16], [2, 4, 11, 8, 6]], reported_statistic="χ2=52.3, df=12", reported_p="<0.0001",
    data_source="Table 2, exact", notes="rows: answers; columns: I-IV MBBS, interns")
UNCAP[d] = "capped at 6 of 8 chi-square tests in Tables 1-2; the 2 remaining tests (items 6-(2) and 7) added"

# 10 Higgins 2016
d = "10.3402/meo.v21.31325"
Q[d] = ("For larger dimensions, the Pearson Chi-square statistic was used.", "methods")

# 11 Lee 2017
d = "10.1080/10872981.2017.1396171"
Q[d] = ("compared between MS2 and MS3 groups using chi-square tests. | cFrom a chi-square test. Results confirmed using Fisher’s exact test (data not shown).", "methods|table footnote")
new(d, "psych_h-lee17_sp16", test_reported="chi-square, SP item 16 'student closed my chart and logged out' (yes / no), MS2 vs MS3",
    counts=[[15, 5], [76, 12]], reported_p=".21", data_source="Table 2, derived (N (%) yes and group sizes MS2 n = 20, MS3 n = 88)",
    reconstruction_note="no = group size minus yes", notes="rows: MS2 / MS3; columns: yes / no; p printed '.21d'",
    q="dFrom a chi-square test", loc="table footnote")
UNCAP[d] = "not capped (5 rows); one more chi-square test found in Table 2 (item 16) and added"

# 12 Min 2016
Q["10.3402/meo.v21.29587"] = ("Lastly, chi-square tests of association were conducted for the combined questions during interview and follow-up assessments in order to assess an overall association between interview and current scores.", "methods")
# 13 Palmer 2018
Q["10.1098/rsos.180885"] = ("The recruited groups were closely matched in gender (Chi square (1, n = 49) = 0.048, p = 0.83)", "results text")
# 14 Iijima 2018
Q["10.1186/s40359-018-0234-3"] = ("the chi-square/Fisher’s exact test for dichotomous/categorical variables | or Fisher’s exact tests [female, index knee K/L grade, presence of bilateral knee pain]) between patients with and without depression.", "methods|table footnote")

# 15 Swenne 2018
d = "10.1186/s40359-018-0265-9"
Q[d] = ("Differences in weight and psychometrics measures were compared using Student’s t-test for independent samples for continuous data and Chi-square tests for categorical data. | ** p < 0.01, ***p < 0.001 by Student’s t-test for continuous data and Chi-square test for categorical data",
        "methods|table footnote")
_nt = "Table 2 marks only p < 0.01 (**) and p < 0.001 (***)"
new(d, "psych_h-swenne18_d_edeq", test_reported="chi-square, depression at presentation, EDE-Q < 2.0 vs >= 2.0 at 1-year follow-up",
    counts=[[17, 108], [11, 34]], reported_p=">=0.01", data_source="Table 2, derived", reconstruction_note="no = group size (125, 45) minus n with depression",
    notes="rows: EDE-Q < 2.0 / >= 2.0; columns: depression yes / no; " + _nt + "; no mark, so p >= 0.01 and the decision at 0.05 is not given")
new(d, "psych_h-swenne18_d_ed", test_reported="chi-square, depression at presentation, no ED vs persisting ED at 1-year follow-up",
    counts=[[14, 85], [14, 57]], reported_p=">=0.01", data_source="Table 2, derived", reconstruction_note="no = group size (99, 71) minus n with depression",
    notes="rows: no ED / persisting ED; columns: depression yes / no; " + _nt + "; no mark, so p >= 0.01 and the decision at 0.05 is not given")
new(d, "psych_h-swenne18_d1_edeq", test_reported="chi-square, depression at 1-year follow-up, EDE-Q < 2.0 vs >= 2.0",
    counts=[[9, 116], [15, 30]], reported_p="<0.001", data_source="Table 2, derived", reconstruction_note="no = group size (125, 45) minus n with depression",
    notes="rows: EDE-Q < 2.0 / >= 2.0; columns: depression yes / no; " + _nt + "; printed 15 (33%)***")
new(d, "psych_h-swenne18_d1_ed", test_reported="chi-square, depression at 1-year follow-up, no ED vs persisting ED",
    counts=[[6, 93], [18, 53]], reported_p="<0.01", data_source="Table 2, derived", reconstruction_note="no = group size (99, 71) minus n with depression",
    notes="rows: no ED / persisting ED; columns: depression yes / no; " + _nt + "; printed 18 (25%)**")
new(d, "psych_h-swenne18_dx_edeq", test_reported="chi-square, ED diagnosis at 1-year follow-up (no ED / AN / BN / OSFEDr), EDE-Q < 2.0 vs >= 2.0",
    counts=[[96, 1, 1, 27], [3, 3, 3, 36]], reported_p="<0.001", data_source="Table 2, exact", notes="rows: EDE-Q < 2.0 / >= 2.0; columns: no ED / AN / BN / OSFEDr; " + _nt + "; printed 3/3/3/36***")
UNCAP[d] = ("capped at 6; 5 more chi-square tests of Table 2 added (depression at presentation and at follow-up, ED diagnosis by EDE-Q group). "
            "Not added: ED diagnosis by ED group (the 'No ED' column prints 0/0/0/0, so the table is not usable).")

# 16 Stevens 2018
d = "10.1186/s40359-018-0254-z"
Q[d] = ("For the binary predictor variables differences between cases with and without ASB at ages 16–21 were examined in cross-tabulations and assessed using chi-square tests.", "methods")
Q["psych_h-stevens18_s1"] = ("This compares to 13% of ALSPAC children who did not have primary school-age behaviour problems (Chi square(1) = 170.6, p < 0.001)", "results text")
new(d, "psych_h-stevens18_nonwork", test_reported="chi-square, ASB at 16-21 (yes / no), mother chose not to work vs did not choose",
    counts=[[56, 162], [22, 42]], reported_statistic="χ2(1) = 1.9", reported_p="0.172", data_source="Table 3, derived",
    reconstruction_note="no = total with predictor (218, 64) minus n with ASB", notes="rows: chose not to work / did not choose; columns: ASB yes / no")
UNCAP[d] = "capped at 6 counts rows; the 7th test (Table 3, non-working mother choice) added"

# 17 Assous 2018
d = "10.1186/s40359-018-0268-6"
Q[d] = ("A two by three contingency table with χ2 tests was used to compare attachment categories (secure versus insecure) and groups (MLD, ELD and control). | Pearson Chi-Square * < =0.05", "methods|table footnote")
new(d, "psych_h-assous18_gender", test_reported="chi-square, gender (male / female), ELD / MLD / control children (2 x 3 table)", software_reported="R 2.4",
    counts=[[8, 26, 8], [3, 9, 15]], reported_statistic="X2(n = 69) =8.865", reported_p="0.03", data_source="Table 1, exact",
    notes="rows: male / female; columns: ELD, MLD, control; the printed p = 0.03 looks large for X2 = 8.865 with 2 df",
    q="Children with DLD and children in the control group were significantly different for gender (X2(n = 69) =8.865, p = 0.03)", loc="results text")
UNCAP[d] = "not capped (1 row); the gender test of Table 1 (counts printed, X2 in the text) was not recorded before; added"

# 18 Krautter 2015
Q["10.2147/amep.s81923"] = ("The distributions of group characteristics pertaining to sex, previous education in a medical profession, and completed medical clerkships were compared using chi-square tests. | #Chi-square test.", "methods|table footnote")
# 19 Bhagat 2016
d = "10.2147/amep.s108477"
Q[d] = ("Fisher’s exact test and Pearson’s chi-square test were used to analyze the data. | Note:aPearson’s chi-square test.", "methods|table footnote")
Q["psych_h-bhagat16_t1"] = ("Fisher’s exact test and Pearson’s chi-square test were used to analyze the data. | Note:aFisher’s exact test.", "methods|table footnote")
# 20 Eberbach 2016
d = "10.2147/amep.s78385"
Q[d] = ("results of asymptotic χ2 tests for categorical variables", "methods")
UNCAP[d] = "1 counts row and 5 sizes rows of 9 chi-square tests in Table 1; the sizes rows give n_tests_same_size = 9, so the other tests are already counted; no rows added"

# 21 Ifanti 2011
d = "10.2147/amep.s25200"
Q["psych_h-ifanti11_i9g"] = ("neither gender (Chi-square; P = 0.222)", "results text")
Q["psych_h-ifanti11_i9y"] = ("nor the year of study (Mann–Whitney U test; P = 0.521)", "results text")
Q["psych_h-ifanti11_s1"] = ("This perception was significantly prevalent among sixth year students compared to fifth year medical undergraduates (Mann–Whitney U test; P = 0.011).", "results text")
Q["psych_h-ifanti11_s2"] = ("Female students were found to give this answer significantly more often than their male colleagues (Chi-Square; P = 0.02)", "results text")
Q["psych_h-ifanti11_s3"] = ("as were fifth year students more than sixth year students (Mann–Whitney U test; P = 0.000).", "results text")
Q["psych_h-ifanti11_s4"] = ("This specific commitment was equally highlighted by both female and male students (Chi-square; P = 0.046).", "results text")
for _i in ("psych_h-ifanti11_s2", "psych_h-ifanti11_s4"):
    CORR[_i] = dict(method_reported_new="asymptotic", note="method corrected 2026-11 from the quote: a plain chi-square test, recorded as asymptotic as the counts row i9g of the same paper")
new(d, "psych_h-ifanti11_s5", test_family="rank_ties", test_reported="Mann-Whitney U, 'quality care' as main commitment, 5th vs 6th year",
    method_reported="unspecified", counts="", exact_stat="", alternative="", reported_p="0.94", data_source="text and Table 2 (n = 134)",
    notes="Table 2 gives counts by sex and year for 5 answers, but the test layout is not clear (see the other sizes rows), so the test is not transcribed",
    counts_public="false", k_paper="2", r_paper="2", n_paper="134", n_tests_same_size="1", data_availability="no statement",
    q="Likewise, year of study was not defined as a predictor of this perception (Mann–Whitney U test; P = 0.94).", loc="results text")
UNCAP[d] = "capped at 6 (2 counts rows, 4 sizes rows); the 5th text test (quality care by year, Mann-Whitney P = 0.94) added as a sizes row"

# 22 Hamlin 2014
d = "10.3389/fpsyg.2014.01563"
Q[d] = ("Infants’ choices were compared using non-parametric binomial tests (for within-condition analyses) and Pearson’s chi-square tests (for across-condition analyses).", "methods")
for _i, _q in [("e1chi", "infants in the Hamlin and Scarf conditions preferred Helpers at significantly different rates (Pearson’s χ2 (df = 1) = 10.54, p = 0.001)"),
               ("e1b1", "(20 of 24, binomial p = 0.002)"), ("e1b2", "(9 of 24 chose the Helper; binomial p = 0.31)"),
               ("e2chi", "infants in the No Bounce and Undirected Gaze conditions preferred Helpers at significantly different rates [Pearson’s χ2 (df = 1) = 4.16, p = 0.04]"),
               ("e2b1", "(19 of 25, binomial p = 0.01)"), ("e2b2", "(12 of 25 chose the Helper; binomial p = 1)")]:
    Q["psych_h-hamlin14_" + _i] = (Q[d][0] + " | " + _q, "methods|results text")
UNCAP[d] = "6 rows; the paper has no other test with counts (the chi-square tests on gender, order, colour and side give no counts and no values); no rows added"

# 23 Frick 2014
Q["10.3389/fpsyg.2014.00386"] = ("asterisks indicate significant chi-square statistics showing more above-chance performing children than in the previous age group | Asterisks indicate a significant difference compared to the previous age group (p < 0.05) in chi-square tests (second column)", "results text|table footnote")

# 24 IJME 2014 (Alers et al.)
d = "10.5116/ijme.5403.2b71"
Q[d] = ("In our analysis, we used a Pearson chi-square test to determine gender differences in our comparison of considerations at the beginning to those at the conclusion of the theoretical stage after three years.", "methods")


def _denom(c, pct, gsize):
    cands = [N for N in range(max(c, 1), 400) if abs(100.0 * c / N - pct) <= 0.0501]
    if gsize in cands:
        return gsize, ""
    near = [N for N in cands if gsize - 20 <= N < gsize]
    if len(near) == 1:
        return near[0], "denominator %d from the percentage" % near[0]
    return None, "no unique denominator for %s%% (%d)" % (pct, c)


_done = {"Internal medicine", "Psychiatry", "Neurology"}
NEW_ROWS_SEEN = []
_skipped = []
_sec = ""
for r in table(d, "Table 1")[3:]:
    if len(r) < 7 or not r[1]:
        _sec = r[0]
        continue
    item = r[0]
    for when, cols, gs, ph in (("start of first year", (1, 2, 3), (214, 78), "1"), ("end of third year", (4, 5, 6), (213, 77), "3")):
        if item in _done:
            continue
        cells = [r[cols[0]], r[cols[1]]]
        p = r[cols[2]]
        cnt, notes, ok = [], [], True
        for cell, g in zip(cells, gs):
            m = re.match(r"^\s*([\d.]+)?\s*\(?(\d+)\)?\s*$", cell)
            if cell.strip() == "0":
                cnt.append([0, g]); notes.append("cell printed '0', group size %d used" % g); continue
            if not m:
                ok = False; notes.append("cell '%s' not readable" % cell); break
            pct, c = m.group(1), int(m.group(2))
            if pct is None:
                cnt.append([c, g - c]); notes.append("cell printed '(%d)' without percentage, group size %d used" % (c, g)); continue
            N, nt = _denom(c, float(pct), g)
            if N is None:
                ok = False; notes.append(nt); break
            if nt:
                notes.append(nt)
            cnt.append([c, N - c])
        short = re.sub(r"[^a-z]", "", item.lower())[:10]
        if not ok:
            _skipped.append("%s (%s): %s" % (item, when, "; ".join(notes)))
            continue
        sig = p.endswith("*")
        _id = "psych_h-ijme14_%s%s%s" % (_sec[:2].lower(), short, ph)
        while any(x["id"] == _id for x in NEW_ROWS_SEEN):
            _id += "b"
        NEW_ROWS_SEEN.append({"id": _id})
        _rb = any("from the percentage" in x for x in notes)
        new(d, _id,
            test_reported="Pearson chi-square, %s: '%s' at %s, female vs male" % (_sec.split(" –")[0].lower(), item, when),
            counts=cnt, reported_p=p.rstrip("*"), data_source=("rebuilt: Table 1 n with denominators from the printed percentages" if _rb else "Table 1, derived (% (n) and group sizes female n = 214 / 213, male n = 78 / 77)"),
            reconstruction_note="second column = denominator minus n; denominator = group size unless the percentage gives another" + ("; " + "; ".join(notes) if notes else ""),
            notes="rows: female / male; columns: yes / no" + ("; marked * in Table 1 (p < 0.05)" if sig else ""))
UNCAP[d] = ("capped at 6 of 66 chi-square tests in Table 1; the other tests of Table 1 added when the count, the percentage and a denominator agree. "
            "Not added (count and percentage do not agree): " + " | ".join(_skipped) +
            ". Table 2 (change over 3 years, 2 x 3 with p) not added: the 'never' option that completes each row is not printed.")

# 25 Vegni 2019
d = "10.3389/fpsyg.2019.01287"
_m = "Subsequently, several Mann-Whitney U tests were run to determine if there were differences in the perception of many gambling’s facets (measured through self-report scores) between gamblers and nongamblers."
Q[d] = (_m, "methods")
for _i, _q in [("s1", "U = 344, z = −4.59, p < 0.001"), ("s2", "U = 357, z = −3.48, p < 0.001"), ("s3", "U = 327, z = −6.27, p < 0.001"),
               ("s4", "U = 519, z = 9.879, p < 0.001"), ("s5", "the Mann-Whitney U test revealed that scores for gamblers (mean rank = 1.8) were significantly higher than for nongamblers (mean rank = 1.14; U = 608, z = 17.52, p < 0.001)"),
               ("s6", "the Mann-Whitney U test revealed that scores for gamblers (mean rank = 1.7) were significantly higher than for nongamblers (mean rank = 1.16; U = 569, z = 14.23, p < 0.001)")]:
    Q["psych_h-vegni19_" + _i] = (_m + " | " + _q, "methods|results text")
UNCAP[d] = "6 sizes rows; the paper reports exactly 6 Mann-Whitney tests; the chi-square tests named in the methods give no values in the text (tables are not in the XML); no rows added"

# 26 Bild 2018
d = "10.3389/fpsyg.2018.01593"
Q[d] = ("we applied the Mann–Whitney U test to investigate whether soundscape evaluations differed significantly between activity types (solitary or socially interactive) according to frequency of use, familiarity with what is heard, location, age and gender. | Results of the Mann–Whitney U test: comparison of soundscape evaluations between users according to level of social interaction.", "methods|table header")
UNCAP[d] = "6 sizes rows of 36 Mann-Whitney tests (Table 6, no per-level counts); n_tests_same_size = 36 in the old rows already counts them; no rows added"

# 27 Grilo Diogo 2015
Q["10.1186/s12909-015-0517-9"] = ("The chi-square test showed no differences between graduates from different schools in terms of gender (chi-square = 11.410, p = 0.076) or admission contingent (chi-square = 17.733, p = 0.124)", "table footnote")

# 28 Casillas 2014
d = "10.1186/1472-6920-14-19"
Q[d] = ("proportion of “3-good/4-very good” responses using Chi-square tests. | Statistical tests- Comparison of proportions: Chi-square.", "methods|table footnote")
UNCAP[d] = "6 sizes rows of 22 chi-square tests (only % printed); n_tests_same_size = 22 in the old rows already counts them; no rows added"
# 29 Pettit 2015
Q["10.1186/s12909-015-0373-7"] = ("(Fisher’s Exact Test for outcomes where more than 20 % of the responses had counts less than 5 and Chi Square Test for all others).", "methods")
# 30 Nagoshi 2019
d = "10.3352/jeehp.2019.16.31"
Q[d] = ("The performance of the 2 cohorts was compared for each checklist item administered during the OSCE using the Mann-Whitney U-test. | P-values are for the results of significance testing at 0.05 using the 2-tailed Mann-Whitney U-test.", "methods|table footnote")
UNCAP[d] = "6 sizes rows of 14 Mann-Whitney tests (Table 2); n_tests_same_size = 14 in the old rows already counts them; no rows added. The McNemar tests of Table 1 (paired data) are not in the scope of the audit"

# 31 Gauer 2016
d = "10.3402/meo.v21.31795"
Q[d] = ("We created two-by-two crosstab tables to determine chi-square and p-values for each of the Top Groups of MCAT scores with each of the Top Group of USMLE scores, and for each of the Bottom Group of MCAT scorers with each of the Bottom Group USMLE scorers.", "methods")
UNCAP[d] = "6 sizes rows of 16 chi-square tests (Table 2, no cell counts); n_tests_same_size = 16 in the old rows already counts them; no rows added"

# 32 Arvidson 2015
d = "10.3402/meo.v20.29297"
Q["psych_h-arvid15_s1"] = ("were more likely to be women (63 vs. 52%; chi-square=7.31, p=0.007)", "results text")
for _i, _q in [("s2", "Chi-square=96.54, p<0.001"), ("s3", "Chi-square=53.24, p<0.001"), ("s4", "Chi-square=91.22, p<0.001"), ("s5", "Chi-square=0.06, p=0.804"), ("s6", "Chi-square=2.05, p=0.152")]:
    Q["psych_h-arvid15_" + _i] = (_q, "table header")
_sz = dict(counts="", exact_stat="", alternative="", counts_public="false", k_paper="2", r_paper="2", n_tests_same_size="1", data_availability="no statement")
new(d, "psych_h-arvid15_s7", test_reported="chi-square, member of a racial/ethnic group underrepresented in medicine (37% vs 15%), extended vs non-extended students",
    reported_statistic="chi-square=49.74", reported_p="<0.001", data_source="text (Results): N = 1,189 non-extended + 215 extended",
    notes="2 x 2 chi-square; only whole percentages, so the counts are not fixed; the old rows said 6 chi-square tests, the paper has 9", n_paper="1404",
    q="more likely to be members of racial/ethnic groups underrepresented in medicine (37 vs. 15%; chi-square=49.74, p<0.001)", loc="results text", **_sz)
new(d, "psych_h-arvid15_s8", test_reported="chi-square, practice in-state (41% vs 41%), not extended vs extended graduates (AMA Physician Masterfile)",
    reported_statistic="Chi-square=0.06", reported_p="0.812", data_source="Table 2 (not extended N = 1,146, extended N = 182; Masterfile n not stated)",
    notes="2 x 2 chi-square; only whole percentages; n of the Masterfile subset not stated, the graduate n (1,328) is used", n_paper="1328",
    q="Chi-square=0.06, p=0.812", loc="table header", **_sz)
new(d, "psych_h-arvid15_s9", test_reported="chi-square, primary care practice (42% vs 42%), not extended vs extended graduates (AMA Physician Masterfile)",
    reported_statistic="Chi-square=0.02", reported_p="0.885", data_source="Table 2 (not extended N = 1,146, extended N = 182; Masterfile n not stated)",
    notes="2 x 2 chi-square; only whole percentages; n of the Masterfile subset not stated, the graduate n (1,328) is used", n_paper="1328",
    q="Chi-square=0.02, p=0.885", loc="table header", **_sz)
UNCAP[d] = "6 sizes rows (old note: 6 tests); the paper has 9 chi-square tests (URM in the text, practice in-state and primary care practice in Table 2); 3 sizes rows added. Old rows give n_tests_same_size = 6: the coordinator can set it to 9 or 1 to avoid a double count"

# 33 Saunders 2016
d = "10.1098/rsos.150710"
Q["psych_h-saund16_s1"] = ("Probability of donating between conditions was analysed using χ2-tests. | A χ2-test also revealed no relationship between condition and whether a donation was made (χ2 (10, N = 1535) = 11.7, p = 0.31).", "methods|results text")
Q["psych_h-saund16_s2"] = ("Probability of donating between conditions was analysed using χ2-tests. | We found no significant difference between monitoring and control in the probability of donating (χ2 (1, N = 1535) < 0.001, p = 0.99).", "methods|results text")
Q["psych_h-saund16_s3"] = ("sex (male)Mann–Whitney UU = 318953.5<0.001", "table header")

# 34 Legg 2017
d = "10.1098/rsos.170284"
Q["psych_h-legg17_s1"] = ("Planned comparisons were performed using Mann–Whitney U-tests to compare the L1 task to the Rule task, the L2 task to the Rule task and the L1 task to the L2 task. | Moreover, error rates were similar across the two perspective-taking versions of the task (Mann–Whitney U-Test: W = 444, p = 0.083).", "methods|results text")
Q["psych_h-legg17_s2"] = ("Planned comparisons were performed using Mann–Whitney U-tests to compare the L1 task to the Rule task, the L2 task to the Rule task and the L1 task to the L2 task. | Error rates in relational trials between the two perspective-taking tasks did not differ (Mann–Whitney U-Test: W = 397.5, p = 0.678).", "methods|results text")
# 35 Kocalevent 2018
Q["10.1186/s40359-018-0249-9"] = ("Group differences were performed using Kruskal-Wallis- and Mann-Whitney-U-Tests", "table footnote")

# 36 Hendaus 2016: Tables 1-2 give the 5-level answers of physicians and students for the 6 items with P in the text
d = "10.2147/amep.s95559"
_m = "Associations between two or more qualitative or categorical variables were assessed using chi-square test."
Q[d] = (_m, "methods")
_t1 = table(d, "Table 1")[1:]
_t2 = table(d, "Table 2")[1:]
for k, (short, p, txtq) in enumerate([("time", "0.016", "( P =0.016)"), ("access", "0.321", "( P =0.321)"), ("ebm", "0.0001", "compared to 87.5% of the physicians ( P =0.0001)"),
                                      ("team", "0.012", "( P =0.012)"), ("weeks", "0.247", "( P =0.247)"), ("safe", "0.0001", "and >90% of students agreed ( P =0.0001)")]):
    a, b = _t1[k], _t2[k]
    cnt = [[num(x) for x in a[1:6]], [num(x) for x in b[1:6]]]
    new(d, "psych_h-hendaus16_" + short, test_reported="chi-square, '%s' (5-point agreement), physicians vs medical students" % a[0],
        counts=cnt, reported_p=p, data_source="Tables 1-2, exact; P in the text (Results)",
        notes="rows: physicians / students; columns: strongly agree, agree, neutral, disagree, strongly disagree. Table 2 header prints 'Strongly disagree' first and 'Strongly agree' last; the text (for example 87.5% vs one-third for evidence-based medicine) shows that the columns have the same order as Table 1, so the labels are read as swapped",
        q=_m + " | " + txtq, loc="methods|results text")
new(d, "psych_h-hendaus16_s2", test_reported="chi-square, feedback from physicians to students (excellent / adequate / needs improvement), physicians vs medical students",
    counts="", exact_stat="", alternative="", reported_p="0.270", data_source="text (Results); % only (10.2/51/38.8 vs 5.7/68.6/25.7), about 49 physicians and 35 students",
    notes="percentages only; n from the percentages (49 and 35), not printed", counts_public="false", k_paper="3", r_paper="2", n_paper="84", n_tests_same_size="1",
    data_availability="no statement", q=_m + " | needs improvement, 38.8% of physicians vs 25.7% of students ( P =0.270)", loc="methods|results text")
UNCAP[d] = ("not capped (1 sizes row); 6 chi-square tests with counts in Tables 1-2 (P in the text) and 1 test with % only (feedback) were not recorded before; added. "
            "Not added: best teacher (P = 0.002), on-call learning (P = 0.002), hours of teaching (P = 0.271): categories not printed")

# 37 Wan 2014
d = "10.3389/fpsyg.2014.01365"
Q[d] = ("We combined the data from the four groups of participants, and performed Chi-square tests with Bonferroni’s correction for multiple testing5 to examine whether certain taste(s) were more often associated with a stimulus than other tastes.", "methods")
UNCAP[d] = "6 sizes rows of 28 goodness-of-fit tests (counts only in Figure 3); n_tests_same_size = 28 in the old rows already counts them; no rows added"

# 38 Lillo-Martin 2014
d = "10.3389/fpsyg.2014.01163"
_m = "A series of chi-square tests were applied to see whether the modality pattern (speech, bimodal, sign) produced by each child was different from that produced by the interlocutor(s) in the same session."
Q[d] = (_m + " | for seven of eight chi-square tests, n = 1356–6724, χ2 = 54.21–1130.18, p < 0.0001", "methods|results text")
_sz = dict(counts="", exact_stat="", alternative="", counts_public="false", k_paper="3", r_paper="2", n_tests_same_size="1",
           data_availability="no statement; Table 2 gives only proportions to 2 decimals")
new(d, "psych_h-lillo14_s7", test_reported="chi-square, modality of utterances (speech / bimodal / sign), child vs interlocutors, IGOR, speech target sessions",
    reported_statistic="χ2(2, n = 4813) = 5.82", reported_p="0.0545", n_paper="4813", data_source="text (Results); Table 1 brackets give 1899 + 2918 = 4817",
    notes="the 8th test of the series (marginal); printed n = 4813", q=_m + " | the effect is marginal at χ2(2, n = 4813) = 5.82, p = 0.0545", loc="methods|results text", **_sz)
new(d, "psych_h-lillo14_s8", test_reported="chi-square, modality of utterances (speech / bimodal / sign), child vs interlocutors, IGOR, sign target sessions",
    reported_statistic="χ2 = 54.21-1130.18 (range over the tests)", reported_p="p < 0.0001 (7 of 8 tests)", n_paper="2302", data_source="text (Results) and Table 1 (1100 + 1202)",
    notes="one of the seven tests with p < 0.0001", **_sz)
_m2 = "A second series of chi-square tests examined the difference between each child's own productions in Speech target sessions and Sign target sessions at comparable ages."
for _c, _n in (("BEN", 4671), ("TOM", 839), ("EDU", 2701), ("IGOR", 2999)):
    new(d, "psych_h-lillo14_ss_" + _c.lower(), test_reported="chi-square, modality of the child's utterances (speech / bimodal / sign), speech vs sign target sessions, " + _c,
        reported_statistic="χ2 = 163.5–1512.58 (range over the four tests)", reported_p="p < 0.0001 for all four tests", n_paper=str(_n),
        data_source="text (Results); n = sum of the child's bracketed counts in Table 1",
        notes="printed n range 943-4671; the Table 1 sum for TOM (839) is below this range, so the n of the tests is not sure",
        q=_m2 + " | This is confirmed by a series of four 2 × 3 chi-square tests of independence (n ranged from 943 to 4671, χ2 = 163.5–1512.58, p < 0.0001 for all four tests",
        loc="methods|results text", **_sz)
UNCAP[d] = ("6 sizes rows of the 8 child-vs-interlocutor tests; the other 2 (IGOR) and the 4 speech-vs-sign tests of each child added as sizes rows (n_tests_same_size = 1). "
            "The old rows give n_tests_same_size = 8: risk of a double count for the 2 IGOR rows. Not added: the developmental per-age comparisons (Table 3), n per test not printed")

# 39 Chen 2014
Q["psych_h-chen14_s1"] = ("A chi-square test revealed that the distribution of strategies was significantly different between the high and low uncertainty conditions, such that more subjects in the high uncertainty condition were multiple-category responders, χ2(2, N = 172) = 41.9, p < 0.01.", "results text")
Q["psych_h-chen14_s2"] = ("The choice patterns did not differ significantly for the category vs. choice frame, χ2(2, N = 172) = 4.4, p > 0.05", "results text")

# 40 Wilson 2013 (IJME)
d = "10.5116/ijme.50f1.48cf"
_m = "To explore satisfaction with rural rotation training experiences, a series of chi-square analyses were conducted."
for _i, _q in [("s1", "The entire group of participants endorsed their training about rural communities as effective (χ2(1) = 105.800; p = <.0005)."),
               ("s2", "The entire group of participants felt their rural training had been satisfactory (χ2(1) =116.485; p=<.0005)."),
               ("s3", "The multi-disciplinary group of participants rated themselves as competent regarding rural issues at a significant rate (χ2(1) = 60.623; p = <.0005)."),
               ("s4", "this same group of participants felt very confident about their rural training (χ2(1) =127.259; p=<.0005)."),
               ("s5", "The group of students also felt their rural training had been adequate (χ2(1) =116.485; p= <.0005)."),
               ("s6", "Through the results revealed here (χ2(1)=117.279; p = <.0005)")]:
    Q["psych_h-ijme13_" + _i] = (_m + " | " + _q, "results text|results text")
UNCAP[d] = "6 sizes rows; the paper reports exactly these 6 chi-square values; no rows added"

# 41 Mosewich 2017 (IJME)
Q["10.5116/ijme.59b7.8023"] = ("Results of chi-square tests showed no significant associations between the level of past physical activity/sport involvement and students’ gender (χ2=4.5, p=0.48)", "results text")
