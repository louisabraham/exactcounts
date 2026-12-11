M1 = "Potential differences in demographic and clinical indicators between the study groups were tested using chi-square and Fisher's exact test for categorical variables, ..."
M1 = "Potential differences in demographic and clinical indicators between the study groups were tested using chi-square and Fisher's exact test for categorical variables, ..."
M2 = "Frequencies of detection of the microbes under investigation are expressed in (%), and chi-square test or Fisher's exact test was used to examine the statistical differences between the study groups."
LOC = "methods|table footnote"
Q = {}
for j, t in zip(range(1, 7), "CFCCFC"):
    Q['random_pmc-4-%d' % j] = (M1 + "|" + ("Chi-square test." if t == 'C' else "Fisher's exact test."), LOC)
NOTE1 = "rows: levels; columns: DM+CP, CP, DM; Table 1 has no p-values, only asterisks (* P<0.05)"
NOTE2 = ("rows: detected / not detected; columns: DM+CP (n=27), CP (n=27), DM (n=20); the Table 2 letters and asterisks come from the "
         "analysis adjusted for age, gender, smoking status and ethnicity (logistic regression), not from the chi-square / Fisher test")
NEW = [
 dict(test_family='contingency_2xk', test_reported="Fisher exact test, regular dental attendance (yes/no) by group (2x3)", method_reported='exact',
      counts=[[0, 2, 2], [31, 27, 18]], exact_stat='prob', reported_p='n.s. (no asterisk)', reported_significant='false', data_source='table 1, exact',
      notes=NOTE1, quote=M1 + "|Fisher's exact test.", qloc=LOC),
 dict(test_family='contingency_2xk', test_reported="Fisher exact test, pocket depth 4-5 mm / >=6 mm, DM+CP vs CP (2x2)", method_reported='exact',
      counts=[[18, 25], [13, 4]], exact_stat='prob', reported_p='<0.05 (asterisk)', reported_significant='true', data_source='table 1, exact',
      notes="rows: 4-5 mm / >=6 mm; columns: DM+CP, CP; the DM group has no value; asterisk on the CP cell (* P < 0.05)", quote=M1 + "|Fisher's exact test.", qloc=LOC),
 dict(test_family='contingency_2xk', test_reported="Chi-square test, P. gingivalis detected by group DM+CP, CP, DM (2x3)", method_reported='asymptotic',
      counts=[[16, 22, 11], [11, 5, 9]], exact_stat='chisq', reported_p='>0.05', data_source='table 2, derived: n minus detected',
      notes="rows: detected / not detected; columns: DM+CP (n=27), CP (n=27), DM (n=20); P > 0.05 from the abstract and the results text", quote=M2 + "|Chi-square test.", qloc=LOC),
 dict(test_family='contingency_2xk', test_reported="Chi-square test, P. intermedia detected by group DM+CP, CP, DM (2x3)", method_reported='asymptotic',
      counts=[[12, 21, 6], [15, 6, 14]], exact_stat='chisq', reported_p='<0.05 (letters, adjusted analysis)', reported_significant='true',
      data_source='table 2, derived: n minus detected', reporting_error_manual='not_checkable', notes=NOTE2, quote=M2 + "|Chi-square test.", qloc=LOC),
 dict(test_family='contingency_2xk', test_reported="Fisher exact test, T. forsythia detected by group DM+CP, CP, DM (2x3)", method_reported='exact',
      counts=[[27, 26, 18], [0, 0, 2]], exact_stat='prob', reported_p='n.s. (no letter)', reported_significant='false',
      data_source='table 2, derived: n minus detected', reporting_error_manual='not_checkable', notes=NOTE2 + "; CP n = 26 (one sample excluded)", quote=M2 + "|Fisher's exact test.", qloc=LOC),
 dict(test_family='contingency_2xk', test_reported="Fisher exact test, T. denticola detected by group DM+CP, CP, DM (2x3)", method_reported='exact',
      counts=[[24, 27, 14], [3, 0, 6]], exact_stat='prob', reported_p='n.s. (no letter)', reported_significant='false',
      data_source='table 2, derived: n minus detected', reporting_error_manual='not_checkable', notes=NOTE2, quote=M2 + "|Fisher's exact test.", qloc=LOC),
 dict(test_family='contingency_2xk', test_reported="Fisher exact test, A. actinomycetemcomitans detected by group DM+CP, CP, DM (2x3)", method_reported='exact',
      counts=[[2, 3, 0], [25, 24, 20]], exact_stat='prob', reported_p='n.s. (no letter)', reported_significant='false',
      data_source='table 2, derived: n minus detected', reporting_error_manual='not_checkable', notes=NOTE2, quote=M2 + "|Fisher's exact test.", qloc=LOC),
]
