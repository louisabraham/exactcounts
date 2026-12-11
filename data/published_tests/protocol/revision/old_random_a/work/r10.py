P = 'PMC8700273'
CH = sent(P, r"Chi-squared tests were applied to compare the histopathologic")
TT = sent(P, r"t-tests were conducted to examine the difference of baseline")
NOTE = "method corrected 2026-11 from the quote: the methods name chi-squared tests only for the histopathologic findings and Student's t-tests for baseline characteristics; the test of this row is not named (the p fits the Pearson chi-square)"
Q = {
 'random_pmc-10-1': (TT, 'methods', 'unspecified', 'Test not named (methods: t-tests for baseline characteristics; p fits Pearson chi-square), male gender, achalasia vs refractory GERD (2x2)', NOTE),
 'random_pmc-10-2': ('none', '', 'unspecified', 'Test not named (p fits Pearson chi-square), erosive esophagitis, achalasia vs refractory GERD (2x2)', NOTE),
 'random_pmc-10-3': ('none', '', 'unspecified', 'Test not named (p fits Pearson chi-square), hiatal hernia, achalasia vs refractory GERD (2x2)', NOTE),
 'random_pmc-10-4': ('none', '', 'unspecified', 'Test not named (p fits Pearson chi-square), esophageal food retention, achalasia vs refractory GERD (2x2)', NOTE),
 'random_pmc-10-5': (CH, 'methods'), 'random_pmc-10-6': (CH, 'methods'),
}
def t3(name, c, p):
    return dict(test_family='contingency_2xk', test_reported="Chi-squared test, %s by achalasia subtype I/II/III (2x3)" % name, method_reported='asymptotic',
                counts=c, exact_stat='chisq', reported_p=p, data_source='table 3, derived', notes='rows: yes / no (derived n minus yes); columns: type I, II, III achalasia',
                quote=CH, qloc='methods')
def tx(name, c, p, rb, notes, test=None, m='asymptotic', q=CH, ql='methods'):
    return dict(test_family='contingency_2xk', test_reported=test or "Chi-squared test, %s, achalasia vs refractory GERD (2x2)" % name, method_reported=m,
                counts=c, exact_stat='chisq', reported_p=p, data_source='rebuilt from % in the results text', reconstruction_note=rb, notes=notes, quote=q, qloc=ql)
N2 = 'rows: achalasia (n=54) / refractory GERD (n=46); columns: yes / no'
NEW = [
 t3('petechiae formation', [[21, 24, 2], [3, 4, 0]], '0.849'),
 t3('hypertrophy of the MM', [[13, 11, 1], [11, 17, 1]], '0.574'),
 tx('petechiae formation', [[47, 7], [32, 14]], '0.033', 'achalasia 47 of 54 (87.0%, results text); GERD 69.6% of 46 = 32', N2),
 tx('hypertrophy of the MM', [[25, 29], [10, 36]], '0.01', 'achalasia 25 of 54 (46.3%); GERD 21.7% of 46 = 10', N2),
 tx('coexistence of petechiae formation and hypertrophy of the MM', [[22, 32], [7, 39]], '0.005', '40.7% of 54 = 22; 15.2% of 46 = 7', N2),
 tx('basal cell hyperplasia or papillae elongation', [[53, 1], [43, 3]], '0.235', 'achalasia 53 of 54 (98.1%); GERD 93.5% of 46 = 43', N2),
 tx('', [[20, 4], [10, 18]], '0.001', '83.3% of 24 = 20 (type I); 35.7% of 28 = 10 (type II); the table is Supplementary Table S1 (not read)',
    'rows: type I (n=24) / type II (n=28); columns: food retention yes / no',
    test='Test not named (p fits Pearson chi-square), esophageal food retention, type I vs type II achalasia (2x2)', m='unspecified', q='none', ql=''),
 tx('', [[4, 8], [9, 3]], '0.041', '33.3% of 12 = 4 (sigmoid); 75.0% of 12 = 9 (non-sigmoid); type I = 24 patients, 12 (50%) sigmoid; Supplementary Table S2 (not read)',
    'rows: sigmoid-type (n=12) / non-sigmoid type I (n=12); columns: hypertrophy of the MM yes / no',
    test='Chi-squared test, hypertrophy of the MM, sigmoid-type vs non-sigmoid type I achalasia (2x2)'),
]
