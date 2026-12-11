# vetagri_h: quotes for old rows and new rows (part old_field_2)

# 1 Koning-Boucoiran 2012
d = "10.1007/s00122-012-1855-1"
Q["vetagri_h-rose12-1"] = ("Chi-square goodness-of-fit test (χ2 at df = 5, n = 124) values to assess a segregation different from 1:1:1:1:1:1 for gametes AB, BC, AC, AO, BO and CO", "table footnote")
_q4 = ("The segregation was tested using a Chi-square goodness-of-fit test (χ2, df = 3) assuming segregation ratios for either tetrasomic or disomic inheritance", "table footnote")
for _i in ("2", "3", "4", "5", "6"):
    Q["vetagri_h-rose12-" + _i] = _q4
Q["vetagri_h-size-rose12-1"] = ("Chi-square goodness-of-fit tests were performed on the segregation data of all markers assuming simplex segregation ratios (1:1 and 3:1).", "methods")
Q["vetagri_h-size-rose12-2"] = ("Chi-square goodness-of-fit test at α = 0.05 to test the hypothesis of a 1:1 ratio coupling: repulsion per linkage group", "table header")
_t = [0.16666666666666666, 0.3333333333333333, 0.3333333333333333, 0.16666666666666666]
_di = [0.25, 0.25, 0.25, 0.25]
for _k, (mk, par, c, model, x2, sig) in enumerate([("RhD206", "P867", [21, 51, 38, 31], "disomic", "13.52", "true"),
                                                    ("Rh65", "P867", [46, 50, 45, 33], "tetrasomic", "16.64", "true"),
                                                    ("Rh65", "P867", [46, 50, 45, 33], "disomic", "4.24", "false"),
                                                    ("RhP507", "P867", [30, 52, 35, 30], "tetrasomic", "6.65", "false"),
                                                    ("RhP507", "P867", [30, 52, 35, 30], "disomic", "8.89", "true")], start=7):
    new(d, "vetagri_h-rose12-%d" % _k, test_reported="Chi-square goodness of fit, SSR %s (%s) classes AB:AO:BO:OO vs %s (%s)" % (mk, par, "1:2:2:1" if model == "tetrasomic" else "1:1:1:1", model),
        counts=c, null_probs=json.dumps(_t if model == "tetrasomic" else _di), reported_statistic="X2=" + x2, reported_significant=sig, data_source="Table 4, exact",
        notes="significance from footnote %s" % ("b (rejected at 0.05)" if sig == "true" else "a (not rejected at 0.05)"), q=_q4[0], loc=_q4[1])
UNCAP[d] = ("capped at 6 counts rows; the 5 other tests of Table 4 added. Table 5 (11 tests, N and X2 only) is covered by the old sizes row with n_tests_same_size = 11; "
            "the 619 marker segregation tests by the sizes row with n_tests_same_size = 619; no rows added for them")

# 2 Richardson 2013
d = "10.1186/1746-4811-9-25"
Q[d] = ("Expected Chi-square P value", "table header")
new(d, "vetagri_h-clover13-5", test_reported="Chi-square goodness of fit, bar transgene PCR+ : PCR- in T1 of line AAT6502 vs 2:1 (lethal homozygote)", counts=[35, 23],
    null_probs="[0.6666666666666666, 0.3333333333333333]", reported_statistic="X2=1.24", reported_significant="false", data_source="text (Results) and Table 2, exact",
    notes="no p printed; text: segregated in a 2:1 ratio; X2 with exact expected counts = 1.04, with expected rounded to 39:19 = 1.25",
    q="The third single copy T-DNA line AAT6502 did not conform to Mendelian expectations and segregated in a 2:1 ratio (Chi squared = 1.24)", loc="results text")
new(d, "vetagri_h-clover13-6", test_reported="Chi-square goodness of fit, bar transgene PCR+ : PCR- in T1 of line AAT6505 vs 3:1 (linked T-DNA loci)", counts=[59, 17],
    null_probs="[0.75, 0.25]", reported_statistic="X2=0.28", reported_significant="false", data_source="text (Results) and Table 2, exact",
    notes="no p printed; text: segregated with a 3:1 ratio",
    q="The 3 copy T-DNA line (AAT6505) also segregated with a 3:1 ratio (Chi squared = 0.28)", loc="results text")
UNCAP[d] = "not capped (4 rows); 2 more goodness-of-fit tests in the Results text (AAT6502 vs 2:1, AAT6505 vs 3:1, same counts as Table 2) added"

# 3 Li 2010
d = "10.1186/1471-2229-10-37"
Q[d] = ("The Chi-square test was performed to check whether a marker segregated in 1:1 ratio.", "methods")
new(d, "vetagri_h-pine10-7", test_reported="Chi-square test 1:1 segregation of the most distorted (hub) AFLP marker of the SSD cluster on linkage group 12", counts=[62, 124],
    null_probs="[0.5, 0.5]", reported_statistic="X2=20.67", reported_significant="true", data_source="rebuilt from Table 2 (o, e)",
    reconstruction_note="o = 62 individuals with the visible allele, N = 2e = 186 genotyped megagametophytes; counts [o, N - o]", notes="significant at X2 > 3.84 (text)")
UNCAP[d] = "capped at 6; the 7th hub marker (LG12) added; the 321 marker tests are covered by the sizes row (n_tests_same_size = 321)"

# 4 Bjelland 2014
d = "10.1186/s13028-014-0081-z"
Q[d] = ("The relationship between the risk factors sex, birth season, sample season and geographical region and the results from the allergen-specific IgE test (+/−) were tabulated and analyzed using a chi-square test. | The chi-square test was performed with a 95% confidence limit using Epitools [26].", "methods|methods")
Q["vetagri_h-size-igedog14-1"] = ("The corresponding P-value, as calculated by chi-squared test, was 0.5166.", "results text")
Q["vetagri_h-size-igedog14-2"] = ("The P-value for the geographical distribution of positive and negative test results (T+/T-), as calculated by chi-squared test, was 0.0008.", "results text")
UNCAP[d] = "6 counts rows and 2 sizes rows; the old note says more tests (birth season x3, region x3): the text gives only one p per factor (T+/T-) for birth season and region (the 2 sizes rows); the O and I tests by birth season and region are not printed; no rows added"
# 5 Krump 2014
d = "10.1186/2046-0481-67-2"
Q["vetagri_h-catar14-1"] = ("Due to the low number of male animals on the farm, Fischer’s exact test was used to evaluate the effect of sex on the occurrence of cataracts.", "methods")
Q["vetagri_h-size-catar14-1"] = ("A chi-square test was applied to evaluate the effect of dam and her parity on the occurrence of cataracts.", "methods")
# 6 Adam 2014
d = "10.1186/2046-0481-67-4"
Q[d] = ("Univariate analysis for the association between potential risk factors and BTV infection among cattle in East Darfur State of Sudan using Chi-square test", "table header")
_rb = dict(data_source="rebuilt from Table 1 (tested and positive per group)", reconstruction_note="negative = animals tested minus animals affected")
new(d, "vetagri_h-btvdarf14-7", test_reported="Chi-square test, seropositive/negative by grazing system (stationary vs nomadic)", counts=[[59, 91], [35, 39]],
    reported_statistic="X2=1.29", reported_p="0.25", notes="rows: positive / negative; columns: stationary, nomadic", **_rb)
new(d, "vetagri_h-btvdarf14-8", test_reported="Chi-square test, seropositive/negative by herd size (small, medium, large)", counts=[[26, 63, 61], [14, 20, 40]],
    reported_statistic="X2=5.14", reported_p="0.08", notes="rows: positive / negative; columns: small, medium, large", **_rb)
new(d, "vetagri_h-btvdarf14-9", test_reported="Chi-square test, seropositive/negative by insect presence (no vs yes)", counts=[[17, 133], [31, 43]],
    reported_statistic="X2=7.48", reported_p="0.01", notes="rows: positive / negative; columns: no, yes", **_rb)
UNCAP[d] = "capped at 6; the 3 other chi-square tests of Table 1 in the JATS full text (grazing system, herd size, insect presence) added; the old note said 9 more, but the JATS Table 1 has only these 3"

# 7 Good 2009
Q["10.1186/2046-0481-62-9-597"] = ("A Chi-square test was used to compare the herd prevalence by province and enterprise type.", "methods")
# 8 O'Brien 2007
d = "10.1186/2046-0481-60-11-667"
Q[d] = ("Data were recorded on pro forma duplicate sheets, collected monthly by a data technician and analysed using the chi-square procedure in Genstat 5 (Release 3.2).", "methods")
Q["vetagri_h-silage07-1"] = ("Prior to selecting herds, a power calculation was carried out to determine the number of animals required in each group to detect statistically significant differences between groups. | A total of 1,100 cows was required in each group to have an 80% probability of detecting a true difference of five percentage units at the 5% significance level", "methods|methods")
QNOTE["vetagri_h-silage07-1"] = "the power calculation names no test or software; the chi-square procedure is named only for the analysis"
# 9 Garmo 2010
Q["10.1186/1751-0147-52-11"] = ("Pearson Chi-square tests were performed to assess the univariate relationships between management systems and the following variables; parity distributions, proportion dried off quarters, AI versus natural mating, season for first AI, proportion of milk samples negative for pathogens, and proportion of milk samples from clinical mastitis negative for pathogens.", "methods")

# 10 Suarez 2018
d = "10.1186/s12917-018-1531-z"
Q[d] = ("Post hoc testing was done by Fischer’s Exact test. | Two-sided, exact (i.e., for the non-parametric tests) probabilities were estimated throughout.", "methods|methods")
new(d, "vetagri_h-dogbcs18-7", test_reported="Fisher's exact test (post hoc), dog sexual status (male neutered / male intact / female neutered / female intact): Netherlands BCS 3 vs Netherlands BCS 5",
    counts=[[14, 20, 20, 13], [11, 6, 5, 4]], reported_p="0.240207", data_source="Table 1, exact; p in the text (Results)",
    notes="rows: NL BCS 3 / NL BCS 5; columns: male neutered, male intact, female neutered, female intact; Dunn-Sidak alpha = 0.005683; the same text gives P = 0.002622 for the Thai comparison (old row vetagri_h-dogbcs18-5, recorded as <0.005683)",
    q="but these differences were not seen in the Dutch dogs (post hoc analysis, Fisher’s Exact test: P = 0.240207) (Table 1).", loc="results text")
QNOTE["vetagri_h-dogbcs18-5"] = "the Results text prints the p of this comparison: 'Fisher’s Exact test: P = 0.002622*'; reported_p can be set to 0.002622"
UNCAP[d] = "capped at 6; the Dutch BCS 3 vs BCS 5 test (P = 0.240207 in the text) added; the other post hoc comparisons are not listed by the paper"

# 11 Rohlf 2021
d = "10.3389/fvets.2021.773779"
_m = "In order to test the stochastic independence of the variables, the Chi-Square test, the Fisher's Exact test and the Wilcoxon Rank test were performed in the part of descriptive farm data."
Q[d] = (_m + " | (pF = Fisher's exact; pC = Chi Square)", "methods|table header")
new(d, "vetagri_h-vhhm21-7", test_reported="Chi-square test, usage of AMS (yes vs no) by participation in veterinary herd health management (yes vs no)", method_reported="asymptotic", exact_stat="chisq",
    counts=[[32, 74], [27, 83]], reported_p="0.3521", data_source="Table 1, exact", notes="rows: VHHM yes / no; printed 'pC 0.3521'")
new(d, "vetagri_h-vhhm21-8", test_reported="Fisher's exact test, future plan in 10 years (8 classes) by participation in veterinary herd health management (yes vs no)", method_reported="exact", exact_stat="prob",
    counts=[[26, 16, 2, 16, 1, 3, 8, 0], [32, 19, 2, 15, 5, 13, 12, 3]], reported_p="0.2692", data_source="Table 1, exact", notes="rows: VHHM yes / no; printed 'pF 0.2692'")
new(d, "vetagri_h-vhhm21-9", test_reported="Chi-square test, open house day (yes vs no) by participation in veterinary herd health management (yes vs no)", method_reported="asymptotic", exact_stat="chisq",
    counts=[[45, 27], [67, 34]], reported_p="0.6026", data_source="Table 1, exact", notes="rows: VHHM yes / no; printed 'pC 0.6026'")
UNCAP[d] = "capped at 6; the 3 other tests with a printed p in Table 1 added (AMS, future plan, open house day); highest qualification and Table 3 have no printed p"

# 12 Tikhenko 2018
d = "10.3390/plants7030055"
Q[d] = ("Segregation for the studied genes and markers were tested by χ2. | χ2 1 Eml-R1a: 1 Eml-R1b", "methods|table header")
Q["vetagri_h-size-rye18-1"] = ("Segregation for the studied genes and markers were tested by χ2. | Segregation for each marker corresponded to the expected gametic ratio of 1:1 ( p > 0.05) in hybrids of wheat with RILs and with rye F1 L6 × V1.", "methods|results text")

# 13 Sandhu 2013
d = "10.3390/plants2030441"
Q[d] = ("F2 and F2:3 segregation patterns for cotyledon color, Chi-square and P-values for three populations of Minsoy (D1D1D2D2;", "table header")
Q["vetagri_h-soyd13-1"] = ("F2 and F2:3 segregation patterns, Chi-square and P-values for populations of Manchu (Ms5Ms5) × T277H (Ms5ms5).", "table header")
Q["vetagri_h-soyd13-2"] = Q["vetagri_h-soyd13-1"]
_n15 = json.dumps([15 / 16, 1 / 16])
_n7 = json.dumps([7 / 16, 4 / 16, 4 / 16, 1 / 16])
for _k, (pop, kind, c, x2, p) in enumerate([("A09-310", "15", [117, 9], "0.17", "0.68"), ("A09-310", "7", [55, 29, 33, 9], "0.43", "0.94"),
                                             ("total of the 3 populations", "15", [353, 21], "1.18", "0.28"), ("total of the 3 populations", "7", [164, 86, 103, 21], "1.81", "0.61")], start=7):
    new(d, "vetagri_h-soyd13-%d" % _k, test_reported=("Chi-square test 15:1, F2 yellow vs green cotyledon, population %s" if kind == "15" else
                                                      "Chi-square test 7:4:4:1, F2:3 families (all yellow : segregating 15:1 : segregating 3:1 : all green), population %s") % pop,
        counts=c, null_probs=_n15 if kind == "15" else _n7, reported_statistic="X2=" + x2, reported_p=p, data_source="Table 2, exact",
        notes="the total row pools the three populations" if "total" in pop else "")
UNCAP[d] = "capped at 6; the 4 other tests of Table 2 (A09-310 and total) added; the total rows pool the three populations of the other rows"

# 14 Molaee 2019
Q["10.3390/ani9090685"] = ("Differences in the distribution of genotype frequencies between sets of SRLV negative and positive samples were tested by chi-square or Fisher’s exact test (when expected values were < 5).", "methods")

# 15 Pierini 2019: Table 1 (breeds) and Table 2 (sex)
d = "10.3390/vetsci6020053"
_qb = ("The Fisher’s exact test and the Chi-square test were used to study associations between categorical variables and the Odds Ratio (OR) was calculated. | Breeds were analysed using the Chi-square (†) or the Fisher’s exact (‡) test.", "methods|table footnote")
_qs = ("The Fisher’s exact test and the Chi-square test were used to study associations between categorical variables and the Odds Ratio (OR) was calculated. | Sex and sexual status were analysed using the Chi-square (†) or the Fisher’s exact (‡) test.", "methods|table footnote")
Q[d] = _qb
_rb = dict(data_source="rebuilt from Table 1 (breed counts) and the group sizes in the Abstract", reconstruction_note="other breeds = group size minus breed count (MCT 98, VTH 13,077)")
_F = dict(method_reported="exact", exact_stat="prob")
_k = 7
for br, a, b, p in [("English Setter", 3, 240, "0.27"), ("Bolognese", 2, 79, "0.12"), ("Pug", 2, 135, "0.27"), ("Miniature Poodle", 1, 450, "0.27"), ("Dachshund", 1, 391, "0.37"),
                    ("Dobermann Pinscher", 1, 186, "1.00"), ("German Shepherd", 1, 743, "0.045"), ("Pointer", 1, 61, "0.37"), ("Shih tzu", 1, 127, "0.61"),
                    ("Springer Spaniel", 1, 159, "1.00"), ("Yorkshire Terrier", 1, 180, "1.00")]:
    new(d, "vetagri_h-mct19-%d" % _k, test_reported="Fisher's exact test, %s vs all other breeds, mast cell tumour dogs (n = 98) vs hospital caselog dogs (n = 13,077)" % br,
        counts=[[a, 98 - a], [b, 13077 - b]], reported_p=p, notes="rows: MCT / VTH; columns: breed / other breeds; marked ‡ (Fisher) in Table 1", q=_qb[0], loc=_qb[1], **_F, **_rb)
    _k += 1
_C = dict(method_reported="asymptotic", exact_stat="chisq")
new(d, "vetagri_h-mct19-%d" % _k, test_reported="Chi-square test, male vs female, MCT dogs vs hospital caselog dogs", counts=[[47, 51], [6739, 6338]], reported_p="0.48",
    data_source="Table 2, exact", notes="rows: MCT / VTH; columns: male / female; marked †", q=_qs[0], loc=_qs[1], **_C); _k += 1
new(d, "vetagri_h-mct19-%d" % _k, test_reported="Fisher's exact test, neutered vs intact male, MCT dogs vs hospital caselog dogs", counts=[[4, 43], [312, 6427]], reported_p="0.28",
    data_source="Table 2, exact", notes="rows: MCT / VTH; columns: neutered male / intact male; marked ‡", q=_qs[0], loc=_qs[1], **_F); _k += 1
new(d, "vetagri_h-mct19-%d" % _k, test_reported="Chi-square test, intact vs spayed female, MCT dogs vs hospital caselog dogs", counts=[[25, 26], [4372, 1966]], reported_p="0.0022",
    data_source="Table 2, exact", notes="rows: MCT / VTH; columns: intact female / spayed female; marked †", q=_qs[0], loc=_qs[1], **_C); _k += 1
new(d, "vetagri_h-mct19-%d" % _k, test_reported="Chi-square test, intact vs spayed/neutered, MCT dogs vs hospital caselog dogs", counts=[[68, 30], [10799, 2278]], reported_p="0.0006",
    data_source="Table 2, exact", notes="rows: MCT / VTH; columns: intact / spay-neuter; marked †", q=_qs[0], loc=_qs[1], **_C)
UNCAP[d] = "capped at 6; the 11 other breed tests (Table 1) and the 4 sex tests (Table 2) added"

# 16 ElTahir 2018
d = "10.1002/vms3.103"
Q[d] = ("A structured questionnaire and Chi‐square (x2) statistical analysis was used to identify related brucellosis risk factors. | Chi‐square analysis of association between potential risk factors and prevalence of brucellosis in goats at individual level in Jabal Al Akhdar", "abstract|table header")
_v = [50, 60, 22, 31, 41, 22, 18, 80]
new(d, "vetagri_h-brucoman18-4", test_reported="Chi-square test, seropositive/negative by village (8 villages), goats, individual level", counts=[[12, 24, 0, 0, 0, 0, 0, 0], [38, 36, 22, 31, 41, 22, 18, 80]],
    reported_statistic="X2=89.677, df=7", reported_p="<0.01", data_source="rebuilt from Table 5 (positive / tested per village)", reconstruction_note="negative = tested minus positive",
    notes="rows: positive / negative; columns: 8 villages in the order of Table 5; the rebuilt table gives X2 = 85.86, not the printed 89.677 (Table 2 gives other positive counts per serological test)",
    q="A Chi‐square (x2) analysis revealed that the individual seroprevalence of brucellosis varied significantly among the villages sampled (Chi‐square = 89.677, df = 7, P < 0.01).", loc="results text")
new(d, "vetagri_h-brucoman18-5", test_reported="Chi-square test, positive/negative herds by village (8 villages), goats, herd level", counts=[[3, 3, 0, 0, 0, 0, 0, 0], [0, 0, 2, 1, 2, 2, 1, 12]],
    reported_statistic="X2=26.000, df=7", reported_p="<0.01", data_source="rebuilt from Table 5 (positive / tested herds per village)", reconstruction_note="negative = herds tested minus positive herds",
    notes="rows: positive / negative herds; columns: 8 villages; the rebuilt table gives X2 = 26.0 (= n, complete separation)",
    q="Moreover, the herd level seroprevalence was also significantly different (Chi‐square = 26.000, df = 7, P < 0.01).", loc="results text")
UNCAP[d] = "not capped (3 rows); the 2 village tests (individual and herd level, counts in Table 5) were not recorded before; added"

# 17 Niemela 2016
d = "10.1186/s12917-016-0687-7"
Q[d] = ("The demographic data and outcome measures at baseline were compared between the two treatment groups using the independent-samples Mann–Whitney U-test, or in the case of nominal categorical variables, Fisher’s exact test or the likelihood ratio test.", "methods")
_rb = dict(data_source="rebuilt from Table 1 (% of 13 placebo and 14 NASHA horses)", reconstruction_note="count = % x group size (13, 14), rounded; each count gives back the printed whole %")
new(d, "vetagri_h-nasha16-7", test_family="rank_ties", method_reported="unspecified", exact_stat="mwu",
    test_reported="Independent-samples Mann-Whitney U test, baseline lameness in the flexion test (levels 2, 3, 4) (ordinal score), placebo vs NASHA", counts=[[1, 8, 4], [4, 7, 3]], reported_p="0.33",
    notes="per-level counts in increasing score order; levels 0 and 1 are empty in both groups", **_rb)
new(d, "vetagri_h-nasha16-8", test_family="rank_ties", method_reported="unspecified", exact_stat="mwu",
    test_reported="Independent-samples Mann-Whitney U test, baseline pain in flexion (levels 0, 1, 2, 3) (ordinal score), placebo vs NASHA", counts=[[0, 4, 3, 6], [1, 4, 5, 4]], reported_p="0.46",
    notes="per-level counts in increasing score order; NASHA 28% for level 3 printed (4 of 14 = 28.6%)", **_rb)
new(d, "vetagri_h-nasha16-9", test_family="contingency_2xk", method_reported="unspecified", exact_stat="prob",
    test_reported="Fisher's exact test or likelihood ratio test, mild findings in radiographs (yes / no), placebo vs NASHA groups", counts=[[7, 6], [7, 7]], reported_p="1.00",
    notes="nominal variable: Fisher or likelihood ratio test; the paper does not say which of the two", **_rb)
UNCAP[d] = "capped at 6; the 3 other baseline tests of Table 1 with counts (flexion test, pain in flexion, radiographs) added; the change-score Mann-Whitney tests of Table 2 have no per-level counts"

# 18 Tanweer 2015
d = "10.3389/fpls.2015.01002"
Q[d] = ("An analysis for goodness of fit to the expected ratio of 3:1, 9:3:3:1, and 15:1 was calculated using the chi square formula χ2 = (O-E)2/E, where O represents observed value and E is the expected value.", "methods")
Q["vetagri_h-riceblast15-1"] = ("The BC2F2 population segregation data were analyzed using a chi-square test (χ2). | df = 2; χ2(0.05,2) = 5.99.", "methods|table footnote")
Q["vetagri_h-riceblast15-2"] = Q["vetagri_h-riceblast15-1"]

# 19 Hashmi 2020
d = "10.3389/fvets.2020.589971"
Q[d] = ("All the considered factors were analyzed using chi-square tests, while positive and negative correlations were done by using the bivariate correlation test. | Chi-Square analysis of associated risk factors.", "methods|table header")
UNCAP[d] = "not capped; the 4th chi-square test (milk production drop vs drug unavailability, X2 = 3.10, P = 0.221) has no printed table and is not rebuilt; not added"

# 20 Lagrada 2020: all drugs of Tables 1 and 2
d = "10.3389/fvets.2020.00329"
Q[d] = ("Proportions of the responses on AMU (i.e., the number of farms reporting use of each AAI) and AMU practices were compared between poultry and swine farms using either the Fisher exact test when there were five or fewer observations in any of the categories or the chi-square test in SAS 9.4. | Significant differences between poultry and swine farms (P ≤ 0.05), Fisher exact test (represented in bold fonts).", "methods|table footnote")
_q2 = ("Significant differences between backyard and commercial farms (P ≤ 0.05), Fisher exact test (represented in bold fonts).", "table footnote")
_old = {"Apramycin", "Gentamicin", "Neomycin", "Streptomycin", "Ceftiofur", "Cephalexin"}
_k = 7
for tab, (g1, n1), (g2, n2), q in (("Table 1", ("poultry", 39), ("swine", 54), Q[d]), ("Table 2", ("backyard", 33), ("commercial", 60), _q2)):
    for r in table(d, tab)[1:]:
        drug = r[1]
        if tab == "Table 1" and drug in _old:
            continue
        def _c(cell):
            m = re.match(r"^\s*(\d+)?\s*\(", cell)
            return int(m.group(1)) if m and m.group(1) else 0
        a, b = _c(r[2]), _c(r[3])
        sig = r[2].strip().endswith("*") or r[3].strip().endswith("*")
        nt = "rows: %s / %s; columns: users / non-users; p not printed; %s" % (g1, g2, "significant (P <= 0.05) from the asterisk" if sig else "no asterisk, read as not significant")
        if r[3].strip().startswith("("):
            nt += "; cell printed '%s' (count missing), read as 0" % r[3].strip()
        new(d, "vetagri_h-amuph20-%d" % _k, test_reported="Fisher's exact test, farms reporting use of %s, %s (n = %d) vs %s (n = %d) farms" % (drug.lower(), g1, n1, g2, n2),
            counts=[[a, n1 - a], [b, n2 - b]], reported_p="<=0.05" if sig else "", reported_significant="true" if sig else "false",
            data_source="rebuilt from %s (users per group and group sizes in the caption)" % tab, reconstruction_note="non-users = group size minus users",
            notes=nt, q=q[0], loc=q[1])
        _k += 1
UNCAP[d] = "capped at 6; the 24 other drugs of Table 1 (poultry vs swine) and the 30 drugs of Table 2 (backyard vs commercial) added"

# 21 Zhang 2013
Q["vetagri_h-size-sesame13-1"] = ("Marker segregation ratios were calculated using the chi-square test.", "methods")
Q["vetagri_h-size-sesame13-2"] = ("The results of a χ2 test showed that segregation distortion markers were distributed on every LG with a distribution very similar to that of all markers (Table 4) except for LG6 and LG11. | χ2 and P indicate χ2 values with one degree of freedom and the corresponding probability, respectively.", "results text|table footnote")

# 22 Agerholm 2014
d = "10.1186/s13028-014-0085-8"
Q["vetagri_h-size-pnst14-1"] = ("Data were analyzed by the Chi-square test, Fisher’s exact test, or the General Linear Model procedure (SAS Institute, Cary, NC, USA). | (χ2 = 1018.93, df = 7, P < 0.0001)", "methods|results text")
Q["vetagri_h-size-pnst14-2"] = ("A full model association test with calculation of exact P-values was performed in PLINK using the options ‘--model’ and ‘--fisher’.", "methods")
UNCAP[d] = "not capped (2 sizes rows); the Fisher test of sex (P = 0.7297) has no printed table and no clear n; not added"

# 23 Mshelia 2013
d = "10.1186/1751-0147-55-56"
Q[d] = ("Prevalence estimates were then compared using the Chi-square test, corrected for the survey design using the second-order correction of Rao and Scott [32].", "methods")
_m = "The concurrent presence of brucellosis was assessed at both the animal and herd level using the chi-square test and the strength of association estimated using the odds ratio."
new(d, "vetagri_h-campy13-1", counts_public="", test_reported="chi-square test, brucellosis (+/-) by campylobacteriosis (+/-), bulls (animal level)", counts=[[81, 131], [27, 363]],
    method_reported="asymptotic", exact_stat="chisq", reported_statistic="X2=91.3", reported_p="<0.0001", data_source="Table 5, exact",
    notes="rows: brucellosis + / -; columns: campylobacteriosis + / -; not survey-weighted (counts as printed)", q=_m + " | Odds ratio = 8.3 (95% CI: 5.2, 13.4), χ2 = 91.3, P < 0.0001", loc="methods|table footnote")
new(d, "vetagri_h-campy13-2", counts_public="", test_reported="chi-square test, brucellosis (+/-) by campylobacteriosis (+/-), herd level", counts=[[76, 121], [2, 51]],
    method_reported="asymptotic", exact_stat="chisq", reported_statistic="X2=23.6", reported_p="<0.0001", data_source="Table 5, exact",
    notes="rows: brucellosis + / -; columns: campylobacteriosis + / -", q=_m + " | Odds ratio = 16.0 (95% CI: 3.8, 67.7), χ2 = 23.6, P < 0.0001", loc="methods|table footnote")
UNCAP[d] = "not capped (5 sizes rows); Table 5 gives 2 chi-square tests with counts (campylobacteriosis vs brucellosis, animal and herd level) not recorded before; added"

# 24 Gagliardi 2015
Q["vetagri_h-size-dogsnp15-1"] = ("An exact test for Hardy-Weinberg equilibrium was performed, and it was confirmed in the Uruguayan Cimarron population.", "results text")
# 25 Kumar 2009
Q["10.4142/jvs.2009.10.1.73"] = ("The expected number of genotypes was compared with the observed genotypes in a Chi-square test for goodness of fit to assess whether the study population was in Hardy-Weinberg equilibrium at these 21 microsatellite loci.", "methods")

# 26 Skovgaard 2015
Q["vetagri_h-size-pigsa15-1"] = ("To adjust for multiple testing with a high number of SNPs, we derived the empirical distribution of the chi-square statistic after 10,000 permutations of the whole dataset. | aAllelic association statistic adjusted for genomic control (Pc1df)", "methods|table footnote")
Q["vetagri_h-size-pigsa15-2"] = ("The association between total number of spa types colonizing over the three-week period (1, 2, or 3) and SNP MARC0099960 genotype (GG, GA, AA) was tested using Fisher’s Exact Test for Count Data.", "methods")
UNCAP["10.1186/s12917-015-0599-y"] = "not capped; the Fisher tests of clonal complexes by genotype have no printed result or table; not added"
# 27 Kim 2012
Q["vetagri_h-size-hanwoo12-1"] = ("Unphased genotypes were tested for deviation from Hardy-Weinberg Equilibrium with the exact test using HapAnalyzer software (ver. 1.0.1;", "methods")
Q["vetagri_h-size-hanwoo12-2"] = ("The associations between the allele, genotype, and haplotype frequencies were analyzed by cross-tabulation using Chi-square (for 2 × 2 tables) and Fisher's exact tests. | Genotype frequencies were compared using Fisher's exact and Chi-square tests.", "methods|table footnote")
# 28 Leal-Bertioli 2016
Q["10.3389/fpls.2016.01635"] = ("The segregation of codominant and dominant loci was compared to the segregation ratios expected under disomic inheritance (1:2:1 for codominant loci and 3:1 for dominant loci), using the chi-square test of the software “Calculation for the chi-square test” (Preacher, 2001).", "methods")
