# econ_h: quotes for old rows and new rows (part old_field_2)

# 1 Arredondo-Trapero 2023
d = "10.3390/jrfm16070342"
Q[d] = ("The statistics used were Pearson’s Chi Square and the contingency coefficient to identify the degree of association between the variables (Table 3).", "methods")
_nt = "rows: yes / no; columns: men / women"
new(d, "econ_h-arre-7", test_reported="Pearson chi-square 2x2, gender (men, women) vs savings destination 'starting, expanding, or operating a business' (yes/no)",
    counts=[[273, 268], [3090, 3676]], reported_statistic="X2=4.632", reported_p="0.031", data_source="table 3, exact", notes=_nt + "; marked * (significant)")
new(d, "econ_h-arre-8", test_reported="Pearson chi-square 2x2, gender (men, women) vs savings destination 'old age or retirement' (yes/no)",
    counts=[[43, 38], [3320, 3906]], reported_statistic="X2=1.644", reported_p="0.200", data_source="table 3, exact", notes=_nt)
UNCAP[d] = "capped at 6 of 8 tests in Table 3; tests 7 and 8 added"

# 2 Pinter 2022
d = "10.3390/economies10120304"
Q[d] = ("the questions was examined using the Chi-square test.", "methods")
Q["econ_h-pint-s1"] = ("in the case of the 40 people, a significant difference occurred only in terms of education (chi-square: 16.639;", "results text")
# 3 Martincic 2022
Q["econ_h-mart-1"] = ("The chi-squared test was used to check the deviation in frequency of responses to | Chi-square test results: χ2 (1) = 0.075, p = 0.838", "results text|table footnote")
Q["econ_h-mart-2"] = ("The chi-square test has been used to determine the deviation in selection of prices | Chi-square test results: χ2 (1) = 0.252, p = 0.615", "results text|table footnote")

# 4 Kraus 2021: tables 3-5 rebuilt from column percentages with the column sizes of the old rows (149, 1353, 514, 310)
d = "10.3390/jrfm14080377"
Q[d] = ("The results of the survey were analyzed with the chi-square test of independence.", "methods")
_N = (149, 1353, 514, 310)
_k = 7
for tab, name, pcts, x2, p in [
        ("3", "lack of willingness and motivation to learn", (89.93, 79.08, 69.07, 81.29), "38.95", "0.000"),
        ("3", "difficulty in disciplining for school duties", (79.19, 69.48, 68.87, 70.32), "6.50", "0.089"),
        ("3", "lack of adult control over the child's development", (75.84, 80.71, 73.74, 71.61), "18.62", "0.000"),
        ("3", "emotional instability", (36.24, 55.28, 71.79, 78.39), "121.24", "0.000"),
        ("3", "aggression", (96.64, 95.27, 94.16, 95.81), "2.15", "0.542"),
        ("4", "action 'intensified observation of the student'", (30.87, 25.06, 21.01, 22.90), "7.28", "0.064"),
        ("4", "action 'organizing the student's free time'", (83.89, 83.59, 88.33, 95.16), "31.28", "0.000"),
        ("4", "action 'maintaining constant contact with guardians'", (55.70, 60.98, 62.06, 58.06), "2.85", "0.414"),
        ("4", "action 'maintaining constant contact with caregivers'", (85.23, 81.01, 71.60, 68.06), "40.71", "0.000"),
        ("4", "action 'help in learning'", (76.51, 54.99, 56.42, 70.00), "44.61", "0.000"),
        ("4", "action 'material support'", (95.30, 95.64, 94.94, 93.87), "1.85", "0.603"),
        ("4", "action 'feeding'", (83.89, 81.74, 84.24, 96.77), "43.42", "0.000"),
        ("4", "action 'psychological help'", (70.47, 67.33, 60.51, 53.55), "26.67", "0.000"),
        ("4", "action 'social therapy classes'", (96.64, 96.38, 98.44, 98.39), "8.78", "0.075"),
        ("4", "action 'motivational interviewing'", (48.32, 38.51, 31.91, 27.74), "26.29", "0.000"),
        ("4", "action 'mediation in conflict situations'", (77.18, 72.65, 66.34, 64.84), "15.27", "0.002"),
        ("5", "cooperation with the Family Court", (97.32, 94.31, 89.69, 91.94), "17.30", "0.001"),
        ("5", "cooperation with the Probation Officer", (97.99, 93.35, 89.69, 88.06), "21.11", "0.000"),
        ("5", "cooperation with the Social Welfare Centre", (70.47, 61.27, 67.51, 76.13), "28.56", "0.000"),
        ("5", "cooperation with the Police", (95.97, 97.12, 94.75, 92.26), "17.18", "0.001"),
        ("5", "cooperation with the Psychological and Pedagogical Counselling Centre", (27.52, 35.03, 32.10, 26.45), "10.74", "0.013"),
        ("5", "cooperation with the Family Support Centre", (87.92, 90.47, 89.69, 91.94), "2.18", "0.537")]:
    no = [round(pp * n / 100) for pp, n in zip(pcts, _N)]
    t = [no, [n - a for a, n in zip(no, _N)]]
    nt = "rows: no / yes; columns: kindergarten, primary, lower secondary, secondary; rebuilt table gives X2 = %.2f" % chisq(t)
    if "mediation" in name:
        nt += "; the kindergarten 'No' % is not printed (only 'Yes' 22.82), so No = 100 - 22.82"
    if "social therapy" in name:
        nt += "; printed X2 = 8.78 does not match (7.78 from the rebuilt table; a digit error is possible)"
    new(d, "econ_h-krau-%d" % _k, test_reported="chi-square test of independence, %s (no/yes) vs type of institution (kindergarten, primary, lower secondary, secondary)" % name,
        counts=t, reported_statistic="X2=" + x2, reported_p=p, data_source="rebuilt from table %s (column percentages)" % tab,
        reconstruction_note="count = column % x column size (149, 1353, 514, 310, the sizes of the old rows), rounded; each rounded count gives back the printed % to 2 decimals",
        notes=nt)
    _k += 1
UNCAP[d] = "capped at 6 of 11 tests in Table 3; the other 5 tests of Table 3 and all 17 tests of Tables 4-5 added (rebuilt with the same column sizes; the rebuilt tables give the printed X2 except one, see notes)"

# 5 Novotna 2022
Q["econ_h-novo-1"] = ("In order to determine the effect of the company size on the existence of a family coun- cil, the χ2 test of independence was applied.", "results text")
Q["econ_h-novo-2"] = ("their validity was subsequently verified through the Mann–Whitney U test, the non-parametric Kruskal–Wallis test and the χ2 test of independence.", "methods")
Q["econ_h-novo-s1"] = ("This assumption was verified by the statistical method of the χ2 test of independence", "results text")
Q["econ_h-novo-s2"] = ("Subsequently, the result was verified by the Mann–Whitney U test, where the p-value was 3.16075 × 10−8, (lower than 0.05 and 0.001 and W = 108.5)", "results text")
Q["econ_h-novo-s3"] = ("was verified by the Mann–Whitney U test, with a p-value (0.635, W = 2480.0)", "results text")
# 6 Filiz 2022
Q["econ_h-filiz-1"] = ("In the chi square test, this difference proves to be significant (p‐value = 0.001).", "results text")
Q["econ_h-filiz-2"] = ("as well as in the chi square test (p‐value = 0.747).", "results text")
Q["econ_h-filiz-3"] = ("It proves to be insignificant both in the Wilcoxon rank sum test (p‐value = 0.752)", "results text")
Q["econ_h-filiz-4"] = ("This dif‐ ference turns out to be statistically significant in the chi square test (p‐value = 0.021).", "results text")

# 7 Askarany 2021
Q["econ_h-aska-1"] = ("The statistical tests such as the t-test and chi-square test only report the adoption rates for sustainable and energy-efficient technologies", "results text")
QNOTE["econ_h-aska-1"] = "the sentence that links the chi-square test to the p (\"significant at less than 0.05%\") is printed twice in overlapping layers in the PDF and is not readable as one sentence; the quote is the clean sentence of the Discussion"
# 8 Chatzitheodoridis 2020
Q["econ_h-chat-1"] = ("Chi square test: Pearson Chi-square 8.774 df = 3, Asymp. Sig. (2-sided) = 0.032.", "table footnote")

# 9 Noori 2016
d = "10.1017/s1930297500007634"
Q[d] = ("To test the relationship between CRT scores and two behavioral anomalies, self-serving bias and base rate fallacy, the Mann-Whitney U test is used, and for other behavioral anomalies, Fisher’s exact test (2-sided).", "table header")
_rb = dict(data_source="rebuilt from table 3 percentages and group sizes (high CRT n = 259, low CRT n = 136, Section 3)",
           reconstruction_note="count = percentage x group size, rounded; each rounded count gives back the printed percentage to 0.1%, and no other count does")
for _k, (name, c, p) in enumerate([("overconfident (self-assessed number of correct answers above the actual)", [[122, 137], [90, 46]], "<0.001"),
                                    ("correct self-assessment of the number of correct answers", [[89, 170], [23, 113]], "<0.001"),
                                    ("underconfident", [[48, 211], [23, 113]], "n.s."),
                                    ("conservatism (prefer to wait rather than sell immediately)", [[168, 91], [115, 21]], "<0.001")], start=7):
    new(d, "econ_h-noori-%d" % _k, test_reported="Fisher exact test (2-sided), %s, high vs low CRT group" % name, counts=c, reported_p=p,
        notes="rows: high CRT, low CRT; columns: chose the option / did not; Table 3 prints '%s'" % p.replace("<0.001", "< 0.001"), **_rb)
UNCAP[d] = "capped at 6; the 4 other Fisher tests of Table 3 added (overconfidence 3 rows, conservatism); the 2 Mann-Whitney tests are on averages (no counts)"

# 10 Garcia 2014
d = "10.1017/s1930297500006835"
Q[d] = ("We report Fisher’s exact tests (one-tailed) when comparing proportions between conditions throughout the paper.", "methods")
_rb = dict(data_source="rebuilt from table 5 percentages (Study 4, 60 participants, 30 per condition)",
           reconstruction_note="count = percentage x 30; all printed percentages are multiples of 1/30")
for _k, (name, c, p) in enumerate([("action judged illegal", [[25, 5], [11, 19]], "<.01"), ("violated perceived intention", [[7, 23], [24, 6]], "<.01"),
                                    ("culpable (should receive ticket)", [[17, 13], [10, 20]], ".06")], start=1):
    new(d, "econ_h-garc-s4-%d" % _k, test_reported="Fisher exact test (one-tailed), Study 4: %s, Breaking Letter Not Spirit vs Breaking Spirit Not Letter" % name,
        counts=c, reported_p=p, notes="rows: conditions (Breaking Letter Not Spirit, Breaking Spirit Not Letter); columns: yes / no; the Table 5 header repeats 'Breaking Letter And Spirit' for the second condition; the text names it 'Breaking Spirit, Not Letter'; 30 per condition assumed (60 participants)", **_rb)
UNCAP[d] = "capped at 6; the 3 Fisher tests of Study 4 (Table 5) added"

# 11 Nettle 2011
d = "10.1371/journal.pone.0026922"
Q[d] = ("We report rate ratios (RR) for frequencies of events in neighbourhood A versus B, and use Fisher's exact test (FET) to test for the significance of such differences. | * significant difference in frequency using Fisher's exact test.", "methods|table footnote")
Q["econ_h-nett-s4"] = ("Mann-Whitney U = 6014708.5, p<0.05).", "results text")

# 12 Raihani 2016
d = "10.1098/rsos.160510"
Q["econ_h-raih-1"] = ("compared with 71/150 of the poor dictators (χ2-test: χ2 = 0.50, p = 0.48, α = 0.05).", "results text")
Q["econ_h-raih-2"] = ("wealth-unstable: 20/129 inconsistent decisions, χ2-test: χ2 = 3.82, d.f. = 1, p = 0.05, α = 0.025).", "results text")
Q["econ_h-raih-3"] = ("Although this preference is not significantly different from chance (binomial p = 0.24, α = 0.02; figure 1)", "results text")
Q["econ_h-raih-4"] = ("73/85 (85.9%) choosers selected the poor-fair partner (binomial p < 0.001, α = 0.004)", "results text")
Q["econ_h-raih-5"] = ("which is a significantly greater preference (χ2-test: χ2 = 16.1, d.f. = 1, p < 0.001, α = 0.006; figure 1).", "results text")
Q["econ_h-raih-6"] = ("37/41 (90.2%) choosers preferred rich over poor dictators if both were fair (binomial p < 0.001, α = 0.005; figure 1)", "results text")
_b = dict(test_family="gof_multinomial", method_reported="exact", null_probs="[0.5, 0.5]", exact_stat="prob")
_c = dict(test_family="contingency_2xk", method_reported="asymptotic", exact_stat="chisq")
new(d, "econ_h-raih-7", test_reported="binomial test, choosers preferring rich over poor partner when both stingy, vs 50%", counts=[36, 7], reported_p="<0.001",
    data_source="text (36/43), derived", notes="adjusted alpha 0.006", q="36/43 (83.7%) choosers preferred rich over poor dictators if both were stingy (binomial p < 0.001, α = 0.006", loc="results text", **_b)
new(d, "econ_h-raih-8", test_reported="chi-square test, preference for the rich partner, both fair (37/41) vs both stingy (36/43)", counts=[[37, 4], [36, 7]],
    reported_statistic="X2=0.32, d.f.=1", reported_p="0.57", data_source="text, derived", notes="rows: both fair / both stingy; columns: rich / poor; alpha 0.05 printed",
    q="χ2-test on the difference: χ2 = 0.32, d.f. = 1, p = 0.57, α = 0.05).", loc="results text", **_c)
new(d, "econ_h-raih-9", test_reported="chi-square test, no preference between rich-fair and poor-fair partners, unstable (22/48) vs stable (6/47) wealth", counts=[[22, 26], [6, 41]],
    reported_statistic="X2=11.0, d.f.=1", reported_p="0.001", data_source="text, derived", notes="rows: unstable / stable; columns: no preference / preference; adjusted alpha 0.008",
    q="compared with 6/47 (12.8%) stating no preference when wealth was stable (χ2-test: χ2 = 11.0, d.f. = 1, p = 0.001, α = 0.008).", loc="results text", **_c)
new(d, "econ_h-raih-10", test_reported="chi-square test, no preference between rich-stingy and poor-stingy partners, unstable (23/49) vs stable (7/50) wealth", counts=[[23, 26], [7, 43]],
    reported_statistic="X2=11.2, d.f.=1", reported_p="<0.001", data_source="text, derived", notes="rows: unstable / stable; columns: no preference / preference; adjusted alpha 0.007",
    q="compared with 7/50 (14.0%) when wealth was stable (χ2-test: χ2 = 11.2, d.f. = 1, p < 0.001, α = 0.007).", loc="results text", **_c)
new(d, "econ_h-raih-11", test_reported="binomial test, choosers preferring the rich-fair partner, stable wealth, vs 50%", counts=[44, 1], reported_p="<0.001",
    data_source="text (44/45), derived", notes="adjusted alpha 0.004", q="(44/45, binomial p < 0.001, α = 0.004)", loc="results text", **_b)
new(d, "econ_h-raih-12", test_reported="binomial test, choosers preferring the rich-fair partner, unstable wealth, vs 50%", counts=[36, 7], reported_p="<0.001",
    data_source="text (36/43), derived", notes="adjusted alpha 0.005", q="unstable (36/43, binomial p < 0.001, α = 0.005;", loc="results text", **_b)
new(d, "econ_h-raih-13", test_reported="Fisher's exact test, preference for the rich-fair partner, stable (44/45) vs unstable (36/43) wealth", counts=[[44, 1], [36, 7]],
    test_family="contingency_2xk", method_reported="exact", exact_stat="prob", reported_p="0.33", data_source="text, derived",
    notes="rows: stable / unstable; columns: rich-fair / other; adjusted alpha 0.03", q="Fisher's exact test on the difference: p = 0.33, α = 0.03).", loc="results text")
UNCAP[d] = "capped at 6; 7 more tests of the text added (3 binomial, 3 chi-square, 1 Fisher); the old note said 4 more"

# 13 Verkoeijen 2014
Q["econ_h-verk-1"] = ("Two chi-square tests revealed a marginally significant relationship between motivation and decision constraint when humans were the team members, χ2(1) = 3.049, p = .089", "results text")
Q["econ_h-verk-2"] = ("Two chi-square tests revealed a marginally significant relationship between motivation and decision constraint ... but not when computers were the team members, χ2(1) = 1.028, p = .311", "results text")

# 14 Wibral 2012
d = "10.1371/journal.pone.0046774"
Q["econ_h-wibr-1"] = ("running a Fisher-Exact test (p = 0.012, n = 91).", "results text")
Q["econ_h-wibr-s1"] = ("(Chi-square-test against uniform distribution, Placebo: p<0.001, n = 45;", "results text")
Q["econ_h-wibr-s2"] = ("(Chi-square-test against uniform distribution, Placebo: p<0.001, n = 45; Testosterone: p = 0.021, n = 46)", "results text")
Q["econ_h-wibr-s3"] = ("This difference is significant (Mann-Whitney-U-test, p = 0.005, n = 91).", "results text")
Q["econ_h-wibr-s4"] = ("There was no correlation between actual and perceived testosterone administration (Pearson’s chi-square test, p = 0.94, n = 51).", "results text")
UNCAP[d] = "not capped (1 counts row, 4 sizes rows); the 12 one-cell binomial tests of the Figure 1 caption are still not recorded (counts only in the figure, as decided by the old audit)"
# 15 Berkman 2015
Q["econ_h-berk-1"] = ("BD (People) = 87 < BD(Group) = 119 (n = 12, P-value = 0.0475, chi-squared).", "results text")
Q["econ_h-berk-2"] = ("The null hypothesis, independence of group number and tolerance with and without socialization, cannot be rejected, because the chi-squared test value 12.358 is less than critical value 19.675.", "results text")
Q["econ_h-berk-3"] = ("The proportions of homogeneity between all participants and the approved sample is tested using chi-square test.", "results text")
# 16 Burton-Chellew 2012
d = "10.1371/journal.pone.0033344"
Q["econ_h-burt-1"] = ("testing if the observed distribution differs significantly, using a chi-square test, from those predicted by p2+2pq+q2 = 1. | χ 2 2 = 1.182, P = 0.554", "methods|results text")
Q["econ_h-burt-2"] = ("66 of 131 females versus 82 of 121 males, Fisher's exact test: P = 0.003", "results text")
Q["econ_h-burt-3"] = ("38 of 131 females versus 30 of 121 males, Fisher's exact test: P = 0.480", "results text")
Q["econ_h-burt-4"] = ("28 of 131 females versus 52 of 121 males, Fisher's exact test: P = 0.0003", "results text")
Q["econ_h-burt-5"] = ("(Binomial sign test: 104 successes in 148 trials, P<0.0001).", "results text")
Q["econ_h-burt-6"] = ("21 of 68 splitters subsequently chose steal versus 23 of 80 stealers who subsequently chose split, Fisher's exact test: P = 0.857", "results text")
Q["econ_h-burt-s1"] = ("they were equally likely to say that they would split (N = 68) or steal (N = 80, Fisher's exact test: P = 0.282).", "results text")
new(d, "econ_h-burt-7", test_reported="Fisher's exact test, changed choice: females (22 of 66) vs males (22 of 82)", counts=[[22, 44], [22, 60]], reported_p="0.470",
    data_source="text, exact (x of n), derived", notes="rows: females / males; columns: changed / kept the stated intention",
    q="(22 of 66 females versus 22 of 82 males, Fisher's exact test: P = 0.470)", loc="results text")
UNCAP[d] = "capped at 6 counts rows; the 7th Fisher test (22/66 vs 22/82) added"

# 17 Vyrastekova 2014
Q["econ_h-vyra-1"] = ("63% of mothers and 46% of fathers were making the altruistic choice (Fisher's exact test, p = 0.020).", "results text")
Q["econ_h-vyra-2"] = ("We report Fisher's exact tests for contrasts between categories of subjects (per sex or per treatment). | This difference is statistically significant (Fisher's exact test, p = 0.000).", "methods|results text")
# 18 Fosgaard 2015
Q["econ_h-fosg-1"] = ("(Pearson chi square test, chi2(1): 3,856, p = 0.050)", "results text")
Q["econ_h-fosg-2"] = ("By means of a non-parametric Pearson Chi square test, we find that the distribution of cooperation types does not differ across the treatments (chi2(12) = 18.593, p = 0.099).", "results text")
QNOTE["econ_h-fosg-2"] = ""
Q["econ_h-fosg-3"] = ("Furthermore comparing the FR and the PCC treatments only we also find that the distributions do not differ significantly (chi2(6) = 6.43, p = 0.38)", "results text")
Q["econ_h-fosg-4"] = ("By means of a non-parametric Pearson Chi square test, we find that the distribution of cooperation types does not differ across the treatments | Making pairwise comparisons give the following: Fr to PCC chi = 6.43, p = 0.38, PCC to ND chi = 8.29, p = 0.22", "results text|results text")
Q["econ_h-fosg-5"] = ("By means of a non-parametric Pearson Chi square test, we find that the distribution of cooperation types does not differ across the treatments | FR to ND: chi = 10.42, p = 0.06.", "results text|results text")

# 19 Hoyer 2018
d = "10.3390/g9040089"
Q[d] = ("Table 6 reports these results in absolute numbers and relative frequencies, as well as the results of a χ2 test. | While the χ2 test statistic is reported, also a Fisher’s exact test is performed to correct for the fact that some of our cells included only less than five observations.", "results text|methods")
Q["econ_h-hoye-1"] = ("Using a Pearson’s χ2 test to test for independence between the scenarios, we find that the test statistic was insignificant", "results text")
Q["econ_h-hoye-6"] = ("A binomial test, with the null hypothesis that there is no difference between the empty equilibrium and the circle equilibrium, reveals that the difference was statistically significant, at the 5% level.", "results text")
new(d, "econ_h-hoye-7", test_family="contingency_2xk", method_reported="exact", exact_stat="prob",
    test_reported="Fisher's exact test, groups in equilibrium (yes/no), disruption vs no disruption treatment", counts=[[32, 5], [36, 1]], reported_p="n.s.", reported_significant="false",
    data_source="table 11, exact", notes="rows: disruption / no disruption; columns: in equilibrium / not; p not printed; text: 'no statistically significant difference'",
    q="A Fisher’s exact test shows no statistically significant difference between the treatments concerning the number of groups that coordinate on equilibrium networks. | We performed a Fisher’s exact test instead of a χ2 test, as we had two cells with less than five entries.", loc="results text|table footnote")
new(d, "econ_h-hoye-8", test_family="contingency_2xk", method_reported="asymptotic", exact_stat="chisq",
    test_reported="chi-square test, circle vs empty equilibrium, no disruption vs disruption treatment", counts=[[17, 15], [10, 21]], reported_statistic="X2=2.7996 *", reported_p="<0.1",
    data_source="table 12, exact", notes="rows: no disruption / disruption; columns: circle / empty; '*' = p < 0.1; text: 'differed significantly at the 10% level'",
    q="However, comparing only the distribution between the circle equilibrium and the empty equilibrium, as shown in the table below, we find that the distribution differed significantly at the 10% level.", loc="results text")
UNCAP[d] = ("capped at 6; 2 more tests with printed counts added (Fisher, Table 11; chi-square, Table 12). Not added: chi-square on the 3 equilibria by treatment (counts only in Figure 5); "
            "the 'binomial tests' on differences between treatments (Section 6.3.1): the table of each test is not clear (a binomial test of 32 vs 39 or 17 vs 10 does not give the printed levels)")

# 20 Filippin 2018
Q["econ_h-fili-1"] = ("Given our between-subject design we will use a Fisher Exact Test to assess whether the fraction of subjects making strictly positive contributions significantly differs across the two treatments. | A one-sided Fisher shows that this difference is significant at 5.3% level.", "methods|results text")
# 21 Lonnqvist 2019
d = "10.3389/fpsyg.2019.00337"
Q[d] = ("A chi-square test of independence was calculated comparing the frequency of the 5/5 choice among those primed with empathy and those in the control group.", "methods")
UNCAP[d] = "not capped; the 2 subgroup chi-square tests (χ2 = 0.4554 and 0.1970) have no printed counts and no stated n; not added"
# 22 Salgado 2018
Q["10.3389/fpsyg.2018.00484"] = ("The Pearson's χ2 test supports the hypothesis that adolescent gender is associated with the choice of the box, χ2(1) = 57.33, p < 0.001.", "results text")
# 23 Lv 2023
d = "10.3389/fpsyg.2023.1292232"
_m = "A χ2-test was conducted for the four conditions."
for _i, _q in [("1", "χ(3)2=0.647,p=0.886"), ("2", "[χ(3)2=19.103,p<0.001]"), ("3", "[χ(2)2=7.471,p=0.024]"), ("4", "χ(3)2=2.276,p=0.517"), ("5", "[χ(3)2=21.152,p<0.001]")]:
    Q["econ_h-lvsh-" + _i] = (_m + " | " + _q, "results text|results text")
new(d, "econ_h-lvsh-6", test_reported="chi-square test across 2 conditions (equal frequencies), emotional expression words, visual flower vs visual eye", counts=[28, 27],
    reported_statistic="X2(1)=0.018", reported_p="0.893", null_probs="[0.5, 0.5]", data_source="table 3, exact",
    notes="rows: visual flower, visual eye; word counts are not independent observations (several words per participant); X2 from [28, 27] = 0.018 matches",
    q=_m + " | There was no significant difference between the Visualized Flower condition and the Visualized Eye condition [χ(1)2=0.018,p=0.893].", loc="results text|results text")
UNCAP[d] = "not capped (5 rows); one more goodness-of-fit test in the text (visual flower vs visual eye, emotional words) added"

# 24 Pacheco 2023
d = "10.3390/g14030049"
Q["econ_h-pach-1"] = ("A Chi-square test retains the hypothesis that the winning percentage is the same across the three contestants at better than the 5% significance level.", "results text")
Q["econ_h-pach-2"] = ("(Fisher’s Exact Test p-value = 0.041)", "results text")
Q["econ_h-pach-3"] = ("Comparing the three countries, a Chi-square test (χ2 1 d.f = 3.619) retains the null hypothesis", "results text")
Q["econ_h-pach-4"] = ("We cannot reject the null hypothesis at the 5% significance level of a Chi-square test (χ2 1 d.f = 0.018), because we obtained a p-value = 0.893 > 0.05.", "results text")
Q["econ_h-pach-s1"] = ("we statistically confirm that the wheel is unbiased (χ2 19 d.f = 17.222).", "results text")
# 25 Dariel 2018
d = "10.3390/g9020037"
Q["econ_h-dari-1"] = ("A Chi-square test rejects the hypothesis that the distribution of types is the same in the CONTROL and SEQUENTIAL treatments (p-value = 0.005).", "results text")
Q["econ_h-dari-2"] = ("A Chi-square test rejects the hypothesis that the distribution of types is the same in the CONTROL and SEQUENTIAL treatments", "results text")
QNOTE["econ_h-dari-2"] = "the p = 0.895 of ORDERED vs CONTROL is printed without the test name; the nearest sentence names the chi-square test of the same comparison type"
for _i in ("3", "4", "5"):
    Q["econ_h-dari-" + _i] = ("A Fisher’s-exact test using each individual as an independent observation indicates that the rate of non-monotonic contribution schedules is significantly higher in SEQUENTIAL than in CONTROL (p-value < 0.001) and ORDERED (p-value < 0.001).", "results text")
UNCAP[d] = "not capped (5 rows); not added: Fisher tests on insignificant slopes (p = 0.081, 0.015) and on conditional cooperators (p = 0.018, 0.03): the counts of these subgroups are not printed"
Q["econ_h-dari-2"] = ("A Chi-square test rejects the hypothesis that the distribution of types is the same in the CONTROL and SEQUENTIAL treatments (p-value = 0.005). The difference between ORDERED and CONTROL is not statistically significant (p-value = 0.895).", "results text")
QNOTE.pop("econ_h-dari-2", None)

# 26 Chowdhury 2021: Table 4 (stage 2) female 8/24, 7/21, 7/24, 12/21; male 6/22, 20/28, 19/25, 15/29 (MH, MT, PH, PT)
d = "10.3390/g12020044"
Q["econ_h-chow-1"] = ("we ran the LR chi-square test with the 2 × 2 contingency table. | For each Chi-sq test we also ran the Fisher’s exact test, and the results remain the same.", "results text|results text")
Q["econ_h-chow-2"] = Q["econ_h-chow-1"]
Q["econ_h-chow-3"] = ("To test this, we again run LR chi-square tests. Indeed, it turns out that in MT, there is a significant gender difference (p = 0.043)", "results text")
Q["econ_h-chow-4"] = ("To test this, we again run LR chi-square tests. Indeed, it turns out that in MT, there is a significant gender difference (p = 0.043); but with the opportunity to pre-plan, there is no significant difference in the proportion of male and females lying (p = 0.666).", "results text")
Q["econ_h-chow-5"] = ("To test these, we again ran LR Chi-square tests between genders for each treatment. The tests showed no gender difference for MH and PT (p > 0.50 for both).", "results text")
Q["econ_h-chow-6"] = ("To test these, we again ran LR Chi-square tests between genders for each treatment. | However, it showed a higher proportion of male telling lies in MT (p = 0.007)", "results text|results text")
_F = {"MH": (8, 24), "MT": (7, 21), "PH": (7, 24), "PT": (12, 21)}
_M = {"MH": (6, 22), "MT": (20, 28), "PH": (19, 25), "PT": (15, 29)}
_q1 = "To test these, we again ran LR Chi-square tests between genders for each treatment."
_k = 7
for desc, a, b, p, sig, q, loc in [
        ("lying in stage 2 in PH, females vs males", _F["PH"], _M["PH"], "0.001", "", _q1 + " | as well as in PH (p = 0.001).", "results text|results text"),
        ("lying in stage 2 in PT, females vs males", _F["PT"], _M["PT"], ">0.50", "false", _q1 + " The tests showed no gender difference for MH and PT (p > 0.50 for both).", "results text"),
        ("males lying in stage 2, MH vs PH", _M["MH"], _M["PH"], "0.001", "", "An LR Chi-square test shows that this difference is significant (p = 0.001) as well.", "results text"),
        ("females lying in stage 2, MH vs PH", _F["MH"], _F["PH"], "0.755", "", "An LR Chi-square test shows that this difference is significant (p = 0.001) as well. Pre-planning does not have such an effect on female subjects (p = 0.755).", "results text"),
        ("females lying in stage 2, MT vs PT", _F["MT"], _F["PT"], "n.s.", "false", "When subjects had an opportunity to tell a lie earlier, and they were myopic (MT) versus they could pre-plan (PT) then the difference was not significant for any gender.", "results text"),
        ("males lying in stage 2, MT vs PT", _M["MT"], _M["PT"], "n.s.", "false", "When subjects had an opportunity to tell a lie earlier, and they were myopic (MT) versus they could pre-plan (PT) then the difference was not significant for any gender.", "results text"),
        ("females lying in stage 2, MH vs MT", _F["MH"], _F["MT"], "n.s.", "false", "Moreover, LR chi-square tests show that for females, there is no significant difference in lying between MH and MT", "results text"),
        ("females lying in stage 2, PH vs PT", _F["PH"], _F["PT"], "0.057", "", "Moreover, LR chi-square tests show that for females, there is no significant difference in lying between MH and MT, and suggestive difference in PH and PT (p = 0.057).", "results text"),
        ("males lying in stage 2, MH vs MT", _M["MH"], _M["MT"], "0.002", "", "Moreover, LR chi-square tests show that ... for males, there is significant difference in lying between MH and MT (p = 0.002)", "results text"),
        ("males lying in stage 2, PH vs PT", _M["PH"], _M["PT"], "0.063", "", "Moreover, LR chi-square tests show that ... and only suggestive difference in PH and PT (p = 0.063).", "results text")]:
    new(d, "econ_h-chow-%d" % _k, test_reported="LR chi-square test (G-test) 2 x 2, " + desc, counts=[[a[0], a[1] - a[0]], [b[0], b[1] - b[0]]],
        reported_p=p, reported_significant=sig, data_source="table 4 (number and proportion lying), group sizes from the proportions",
        reconstruction_note="group size = number lying / printed proportion (unique integer); not lying = group size - number lying",
        notes="rows: first / second group; columns: lied / did not lie; text: 'For each Chi-sq test we also ran the Fisher's exact test, and the results remain the same'", q=q, loc=loc)
    _k += 1
UNCAP[d] = "capped at 6; the 10 other LR chi-square tests of the second stage (Table 4, Results 3, 4A, 4B) added; 4 of them have no printed p (text: not significant)"

# 27 Kotkova Striteska 2020
d = "10.3390/ijfs8040075"
Q[d] = ("Pearson’s chi-squared test was used to test the hypotheses concerning the random variable’s", "methods")
for _i, _q in [("1", "The value of Pearson’s chi-squared test of independence (1) is χ2 = 6.913."), ("2", "In this case, the value of Pearson’s testing criteria is χ2 = 25.223"),
               ("3", "The value of Pearson’s test statistic is χ2 = 3.409, and the corresponding p-value is p = 0.182"), ("4", "In this case, the value of Pearson’s testing criteria is χ2 = 22.306"),
               ("5", "The value of Pearson’s testing criteria is χ2 = 30.913, and the corresponding p-value is almost zero")]:
    Q["econ_h-kotk-" + _i] = (Q[d][0] + " | " + _q, "methods|results text")
# 28 Karagozoglu 2022
d = "10.3390/g13060074"
Q["econ_h-kara-1"] = ("(0.756 vs. 0.452, Fisher’s exact test, two‐sided, p = 0.007)", "results text")
Q["econ_h-kara-2"] = ("(0.622 vs. 0.461, Fisher’s exact test, two‐sided, p = 0.346)", "results text")
Q["econ_h-kara-3"] = ("Fisher’s exact test, two‐sided, p = 0.227)", "results text")
Q["econ_h-kara-4"] = ("EX‐T and EN‐T (0.452 vs. 0.461, Fisher’s exact test, two‐sided, p = 1.000).", "results text")
Q["econ_h-kara-s1"] = ("EN‐D was more frequently chosen (37 times) than EN‐T (13 times) in the endogenous treatment (Fisher’s exact test, one‐sided, p =", "results text")
UNCAP[d] = "not capped; the Fisher test of the choice of EN-T vs EN-D by gender has no printed counts; not added"
# 29 Hung Anh 2019
d = "10.3390/economies7030066"
for _i in ("1", "2", "3", "4"):
    Q["econ_h-hung-" + _i] = ("Methods of data analysis such as descriptive statistics; cross tabulation and chi-square test; | Note: * Significant at P < 0.05.", "methods|table footnote")
Q["econ_h-hung-5"] = ("Chi-Square Tests Value df Asymp. Sig. (2-sided) Exact Sig. (2-sided) Pearson", "table header")
Q["econ_h-hung-6"] = ("Fisher’s Exact Test 10.509 0.030", "table header")
_y = [[8, 60, 75, 35, 5], [18, 39, 57, 16, 3]]
new(d, "econ_h-hung-7", test_reported="likelihood ratio chi-square (SPSS), SC vs non-SC farmers, coffee yield class", counts=_y, method_reported="asymptotic", exact_stat="prob",
    reported_statistic="G=10.710, df=4", reported_p="0.030", data_source="table (yield distribution, Section 3.4), exact",
    notes="SPSS Chi-Square Tests table, row 'Likelihood Ratio', column 'Asymp. Sig. (2-sided)'; the same table gives Exact Sig. 0.036 (row econ_h-hung-9)",
    q="Likelihood Ratio 10.710 4 0.030 0.036", loc="table header")
new(d, "econ_h-hung-8", test_reported="Pearson chi-square (SPSS, exact significance), SC vs non-SC farmers, coffee yield class", counts=_y, method_reported="exact", exact_stat="chisq",
    reported_statistic="X2=10.690, df=4", reported_p="0.028", data_source="table (yield distribution, Section 3.4), exact",
    notes="SPSS Chi-Square Tests table, row 'Pearson Chi-Square', column 'Exact Sig. (2-sided)'",
    q="Chi-Square Tests Value df Asymp. Sig. (2-sided) Exact Sig. (2-sided) Pearson", loc="table header")
new(d, "econ_h-hung-9", test_reported="likelihood ratio chi-square (SPSS, exact significance), SC vs non-SC farmers, coffee yield class", counts=_y, method_reported="exact", exact_stat="prob",
    reported_statistic="G=10.710, df=4", reported_p="0.036", data_source="table (yield distribution, Section 3.4), exact",
    notes="SPSS Chi-Square Tests table, row 'Likelihood Ratio', column 'Exact Sig. (2-sided)'; no LR ordering in the exact tool (probability ordering used)",
    q="Likelihood Ratio 10.710 4 0.030 0.036", loc="table header")
UNCAP[d] = "capped at 6; the SPSS table of the yield test also prints the likelihood ratio test (asymptotic and exact) and the exact Pearson p; 3 rows added (same table as rows 5-6)"

# 30 Cruz-Ruiz 2022
d = "10.3390/economies10060133"
Q[d] = ("The Chi-Square Test is show in Table 4. | Pearson Chi-Square 76,469 a 12 0.000", "results text|table header")
new(d, "econ_h-cruz-2", test_reported="likelihood ratio chi-square (SPSS crosstab), trips per year (1-5) vs level of income (4 classes)", method_reported="asymptotic", exact_stat="prob",
    counts=[[50, 68, 52, 38], [36, 50, 66, 30], [16, 26, 42, 64], [4, 18, 20, 24], [6, 6, 10, 28]], reported_statistic="G=76,643, df=12", reported_p="0.000",
    data_source="table 3 (counts), table 4, exact", notes="decimal comma in the statistic; SPSS 'Likelihood Ratio' row of the Chi-Square Tests table; same table as econ_h-cruz-1",
    q="The Chi-Square Test is show in Table 4. | Likelihood Ratio 76,643 12 0.000", loc="results text|table header")
UNCAP[d] = "not capped; the SPSS table also prints the likelihood ratio test on the same counts; added (the linear-by-linear association test is not in the test families)"

# 31 Blazek 2023
d = "10.3390/jrfm16040219"
Q[d] = ("The hypothesis is confirmed using crosstabs and Pearson’s chi-square.", "results text")
for _i, _t in [("1", "Table 7. Chi-square test (enterprise size vs. change in the ROA 2019 profitability indicator)."), ("2", "9. Chi-square test (enterprise size vs. change in the ROA 2020 profitability indicator)."),
               ("3", "Table 11. Chi-square test (enterprise size vs. change in the ROA 2021 profitability indicator)."), ("4", "Table 13. Chi-square test (enterprise size vs. change in the ROE 2019 profitability indicator)."),
               ("5", "Table 15. Chi-square test (enterprise size vs. change in the ROE 2020 profitability indicator)."), ("6", "Table 17. Chi-square test (enterprise size vs. change in the ROE 2021 profitability indicator).")]:
    Q["econ_h-blazek-" + _i] = ("The hypothesis is confirmed using crosstabs and Pearson’s chi-square. | " + _t, "results text|table header")
UNCAP[d] = "6 sizes rows of 9 tests (ROS 2019-2021 in Tables 19-23 not recorded); n_tests_same_size = 9 in the old rows already counts them; no rows added"

# 32 Gajdosikova 2022
d = "10.3390/jrfm15100426"
Q[d] = ("the given variables was tested using Pearson’s chi-square test (at a significance level", "methods")
Q["econ_h-gajd-1"] = (Q[d][0] + " | Table 2. Chi-square test (firm size vs. discretionary accruals).", "methods|table header")
Q["econ_h-gajd-2"] = Q["econ_h-gajd-1"]
Q["econ_h-gajd-5"] = (Q[d][0] + " | Table 4. Chi-square test (legal form vs. discretionary accruals).", "methods|table header")
Q["econ_h-gajd-6"] = Q["econ_h-gajd-5"]
UNCAP[d] = "6 sizes rows (Pearson chi-square, 3 tables x 2 periods): all Pearson tests recorded. The likelihood ratio tests printed in the same tables (6) are not added as sizes rows: the paper uses the Pearson test"

# 33 Lamprinidou 2022
d = "10.3390/economies10070152"
_m = "The Chi-square test (χ2 ) was used to investigate if there are statistically significant"
for _i, _q in [("1", "[χ2 (1) = 9.014, p = 0.003]"), ("2", "[χ2 (2) = 9.333, p = 0.025]"), ("3", "[χ2 (3) = 3.438, p = 0.064]"), ("4", "[χ2 (3) = 3.296, p = 0.069]")]:
    Q["econ_h-lamp-" + _i] = (_m + " | " + _q, "methods|results text")
UNCAP[d] = "not capped (4 sizes rows); the SPSS tables also print Fisher's exact p for the 2 x 2 tests (0.006, 0.095, 0.154); not added as sizes rows (counts not printed; the paper uses the chi-square test)"
# 34 Uribe-Linares 2023
d = "10.3390/economies11050132"
Q["econ_h-urib-1"] = ("Table 1. Chi-square tests of digital transformation and consumer behaviour. | Pearson’s Chi-square 102.172 a 4 0.000", "table header|table header")
for _i in ("2", "3", "4", "5"):
    Q["econ_h-urib-" + _i] = ("Table 2. Chi-square tests of specific hypotheses (unified).", "table header")
# 35 Khassenova 2023
d = "10.3390/economies11060160"
Q[d] = ("The relationship between two variables related to the nominal or ordinal scale is | tested using Pearson’s chi-squared test, in which it is tested whether there is a significant | Table 3. Pearson’s chi-squared test results.", "methods|methods|table header")
UNCAP[d] = "6 sizes rows of 14 tests (Table 3); the old rows give n_tests_same_size = 11 (2 x 6 tables) and the 2 x 5 row; the other tests are counted there; no rows added"

# 36 Laksono 2022
Q["10.3390/economies10080196"] = ("The Chi-Square test was employed to create a bivariate comparison in the early stages", "methods")
# 37 Rodriguez Rangel 2020
Q["econ_h-rodr-1"] = ("A standard test for the null hypothesis of CSR is the χ2 Pearson goodness-of-fit", "methods")

# 38 Megbowon 2023: Table 3 sociodemographic tests (sizes rows; % only)
d = "10.3390/economies12010002"
Q[d] = ("The result of the sim- ple Pearson chi-square test for independence reported in Table 3 indicates a significant", "results text")
Q["econ_h-megb-1"] = ("Primarily, the result of the simple Pearson chi-square test for independence reported in Table 2 indicates a significant", "results text")
for _i in ("2", "3", "4"):
    Q["econ_h-megb-" + _i] = Q["econ_h-megb-1"]
_sz = dict(counts="", exact_stat="", alternative="", counts_public="false", r_paper="2", n_tests_same_size="1", data_availability="NIDS panel data (public, DataFirst)")
_k = 7
for var, k_emp, k_for, p_emp, p_for in [("age group (3)", 3, 3, "<0.00", "<0.01"), ("education attainment (6)", 6, 6, "<0.00", "<0.01"), ("race (4)", 4, 4, "<0.00", "<0.01"),
                                        ("place of residence (urban/rural)", 2, 2, "<0.01", "<0.01"), ("province (9 + outside SA)", 10, 9, "<0.01", "<0.01"),
                                        ("mental health (good/poor)", 2, 2, "<0.00", "<0.05"), ("health status (good/poor)", 2, 2, "<0.00", "<0.01")]:
    for outcome, k, n, p in (("employment status (yes/no)", k_emp, "18718", p_emp), ("employment status (yes/no), formal sector employment", k_for, "6785", p_for)):
        new(d, "econ_h-megb-%d" % _k, test_reported="Pearson chi-square test for independence, %s vs %s" % (outcome, var),
            reported_p=p, data_source="Table 3 (employment n = 18,718; employed n = 6785); percentages only", k_paper=str(k), n_paper=n,
            notes="p printed '%s' in Table 3%s" % (p.replace("<", "p < "), "; 'Outside SA' has 0 and 0 in the formal sector column, so k = 9" if (k == 9) else ""), **_sz)
        _k += 1
UNCAP[d] = "capped at 6; the 14 other chi-square tests of Table 3 added as sizes rows (percentages only)"

# 39 Damschroder 2007
_m = "We used χ2 tests to compare differences in frequencies for these types of occurrences between the formats."
Q["econ_h-dams-1"] = (_m + " | The rate of exclusions were similar across the four versions of survey (p=.22.).", "methods|results text")
Q["econ_h-dams-2"] = ("The rate of zero or missing values was comparable across the four versions (Chisquare; p=.60).", "results text")
for _i in ("3", "4", "5"):
    Q["econ_h-dams-" + _i] = (_m, "methods")
# 40 Cerioli 2019
Q["econ_h-ceri-1"] = ("we obtain v { 1 } ( t ) = 62.6 and ζ ^ 0.99 = 27.3 , based on T * = 10,000 simulated traders with the same values of m t and n t .", "results text")
QNOTE["econ_h-ceri-1"] = "the SI Table S7 (15 more traders) was not read (as in the old audit); not added"
# 41 Fabiansson 2012
Q["econ_h-fabi-1"] = ("A chi-square test for independence with Yates Correction indicated no significant association between experimental condition and suspicion rates, χ2 (1, n = 57) = .44, p = .51, phi = .14.", "results text")
Q["econ_h-fabi-2"] = ("A chi-square test for independence with Yates Correction indicated no significant association between experimental condition and suspicion rates, χ2 (1, n = 112) = .12, p = .72, phi = .05.", "results text")

# 42 Schudy 2018
d = "10.3390/g9010014"
Q["econ_h-schu-1"] = ("Testing in Perfect Privacy is significantly more likely than in Disclosure Duty (χ2-test, p-value = 0.001).", "results text")
Q["econ_h-schu-2"] = ("Also, testing in Imperfect Privacy is significantly more likely than in Disclosure Duty (χ2-test, p-value = 0.001).", "results text")
Q["econ_h-schu-3"] = ("Testing frequencies in Perfect Privacy and Imperfect Privacy do not significantly differ (χ2-test, p-value = 0.631).", "results text")
UNCAP[d] = "not capped (3 sizes rows); 7 more chi-square / Fisher tests on matching and disclosure (Figure 2) have neither counts nor the n of the subgroups; not added"
# 43 Cartwright 2020
d = "10.3390/g12010001"
Q["econ_h-cart-1"] = ("however, the distribution is not statistically significantly different (p > 0.1 for Studies 1 and 2, Fisher’s exact test).", "results text")
Q["econ_h-cart-2"] = Q["econ_h-cart-1"]
Q["econ_h-cart-3"] = ("but the difference is not statistically significant (p > 0.1 for Studies 1 and 2, Mann–Whitney test and Epps–Singleton two-sample test).", "results text")
Q["econ_h-cart-4"] = Q["econ_h-cart-3"]
Q["econ_h-cart-5"] = ("(p = 0.66 Fisher’s exact test, p = 0.83 Mann–Whitney test).", "results text")
Q["econ_h-cart-6"] = Q["econ_h-cart-5"]
_sz = dict(counts="", exact_stat="", alternative="", counts_public="false", k_paper="11", r_paper="2", n_tests_same_size="1", data_availability="not stated",
           data_source="Section 5 (Study 1: 30 + 62 subjects; Study 2: 39 + 38); distributions only in Figure 3", test_family="rank_ties", method_reported="unspecified")
for _k, (what, n, p, q) in enumerate([("all treatments", "169", "0.035", "This effect is significant if we compare overall reported payoffs (p = 0.035,"),
                                       ("constant-sum treatments", "100", "0.077", "but there is only a marginally statistically significant effect if we just look at the constant sum (p = 0.077, Mann–Whitney)"),
                                       ("mutual-gain treatments", "69", "0.42", "and no effect if we focus on the mutual-gain (p = 0.42, Mann–Whitney).")], start=7):
    new(d, "econ_h-cart-%d" % _k, test_reported="Mann-Whitney test, personal-benefit marks (0-10), UK (Study 1) vs China (Study 2), " + what, n_paper=n, reported_p=p,
        notes="k = 11 possible marks (0-10); n = sum of the subjects of the compared treatments", q=q, loc="results text", **_sz)
UNCAP[d] = "capped at 6 sizes rows; the 3 Mann-Whitney tests of the UK-China comparison added as sizes rows; the runs test (p > 0.1, Mann-Whitney) is not added (the number of levels of the runs is not stated)"

# 44 Agyemang 2023
d = "10.1016/j.heliyon.2023.e18276"
Q[d] = ("Benford Chi-Square test: The goodness of fit test (Pearson Chi-Square) is well known to investigate whether a given set of data Z1,Z2,…,Zn fit a particular distribution function Q0.", "methods")
UNCAP["10.1016/j.heliyon.2023.e18276"] = "not capped (2 sizes rows); the other Benford tests (Tables 5, 8, 9, 12, 13) have no n in the text; not added"

# 45 Azevedo 2021
Q["10.1016/j.mex.2021.101575"] = ("Second, chi-square is used to test the statistical significance to the whole distribution in observed frequency of first digit and first two digits against their expected frequency under Benford's Law.", "methods")

# 46 Chamboko 2021: Table 2 rebuilt (bettors n = 304, non-bettors n = 736; unique solution, all 7 rebuilt tables give the printed X2)
d = "10.3390/ijfs9010010"
Q[d] = ("The Chi-square test for association is used to", "methods")
_nb, _nn = 304, 736
for _k, (name, a, b, x2, p) in enumerate([("ever been late in repaying a loan taken from the phone", 165, 332, "7.2467", "0.007"),
                                           ("received SMS to encourage repayment on overdue balance", 174, 375, "3.4107", "0.065"),
                                           ("payments due on multiple loans at the same time and could not make all payments", 76, 127, "8.2140", "0.004"),
                                           ("borrowed to pay loan", 54, 108, "1.5613", "0.211"),
                                           ("sold assets or belongings to pay loan", 23, 29, "5.9536", "0.015"),
                                           ("gone without enough food to eat", 94, 218, "0.1735", "0.677"),
                                           ("gone without medicine or medical treatment that was needed", 70, 151, "0.8100", "0.368")], start=6):
    new(d, "econ_h-ijfs910-%d" % _k, counts_public="", test_reported="chi-square test for association, bettor (yes/no) vs " + name, counts=[[a, _nb - a], [b, _nn - b]],
        reported_statistic="X2=" + x2, reported_p=p, data_source="rebuilt from table 2 row percentages (2 decimals) and n = 1040",
        reconstruction_note="the only bettor group size in 250-360 for which all 14 row percentages of Table 2 give integer counts is 304 (non-bettors 736); count = % x group size, rounded; each rebuilt table gives the printed X2 to 4 decimals",
        notes="rows: bettor yes / no; columns: outcome yes / no",
        q="Chi-square tests were employed to check on the associations of these covariates and outcomes.", loc="results text")
UNCAP[d] = "not capped (5 sizes rows, Table 1); the 7 chi-square tests of Table 2 were not recorded before; added as counts rows rebuilt from the 2-decimal row percentages (unique group sizes, printed X2 reproduced)"

# 47 Ghazal 2014
d = "10.1017/s1930297500004952"
Q["econ_h-ghaz-1"] = ("We also performed a non-parametric chi-square test to examine the relationship between numeracy and framing effects; we found that highly numerate participants selected more normatively superior decisions for gains (52% vs 39%, χ(1) 46.1, p <.0001)", "results text")
Q["econ_h-ghaz-2"] = ("We also performed a non-parametric chi-square test to examine the relationship between numeracy and framing effects; ... and for losses (82% vs 68%, χ (1) 75.7, p < .0001)", "results text")
Q["econ_h-ghaz-3"] = ("We also conducted non-parametric chi-square test; results indicated that highly numerate participants made more patient choices (90% vs 79%, χ (1) 72.4, p <.0001)", "results text")
UNCAP["10.1073/pnas.1806617115"] = "not capped (1 sizes row); the old note says 15 more traders in SI Table S7; the SI was not read (not in the JATS file); no rows added"
UNCAP["10.3390/g14030049"] = "not capped; the contestant 2 test (p = 0.225) has no group sizes for France and USA (as in the old audit); not added"
