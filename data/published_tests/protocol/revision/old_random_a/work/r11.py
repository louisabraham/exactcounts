P = 'PMC9827429'
F = sent(P, r"using Fisher.s exact test for categorical variables")
Q = {'random_pmc-11-%d' % j: (F, 'methods') for j in range(1, 7)}
N1 = 'rows: cluster I (N=18) / cluster II (N=139)'
N2 = 'rows: cluster I (N=18) / cluster II (N=131, hospital outcome data)'
def r(t, c, p, src, notes, rb=''):
    return dict(test_family='contingency_2xk', test_reported="Fisher exact test, %s" % t, method_reported='exact', counts=c, exact_stat='prob',
                reported_p=p, data_source=src, reconstruction_note=rb, notes=notes, quote=F, qloc='methods')
NEW = [
 r("sepsis severity (sepsis, severe sepsis, septic shock), cluster I vs II (2x3)", [[0, 4, 14], [57, 58, 24]], '< 0.001', 'table 1, exact', N1),
 r("hospital mortality, cluster I vs II (2x2)", [[6, 12], [6, 125]], '0.001', 'table 2, derived: N minus deaths', N2 + '; columns: died / alive'),
 r("one year mortality, cluster I vs II (2x2)", [[8, 10], [24, 98]], '0.032', 'table 2, derived: denominator minus deaths (8/18, 24/122)', 'rows: cluster I / cluster II; columns: died / alive'),
 r("one year mortality among survivors, cluster I vs II (2x2)", [[2, 10], [18, 98]], '>0.999', 'table 2, derived: denominator minus deaths (2/12, 18/116)', 'rows: cluster I / cluster II; columns: died / alive'),
 r("chronic critical illness (early death, CCI, non-CCI), cluster I vs II (2x3)", [[2, 11, 5], [2, 39, 90]], '0.001', 'table 2, exact', N2),
 r("kidney disease (ESKD, CKD no AKI, AKI and CKD, AKI no CKD, no renal disease), cluster I vs II (2x5)", [[3, 0, 7, 7, 1], [0, 5, 10, 52, 64]], '<0.001', 'table 2, exact', N2 + '; the p is printed on the row "Kidney disease 17 (94) vs 67 (52)"; the 2x2 any / none gives p = 0.0003, also < 0.001'),
 r("acute kidney injury severity (none, stage 1, 2, 3), cluster I vs II (2x4)", [[4, 2, 5, 7], [69, 33, 18, 11]], '<0.001', 'table 2, derived: none = N minus AKI', N2 + '; the 2x2 AKI yes / no gives Fisher p = 0.022, so the stages are used (p = 0.0006)'),
 r("renal replacement therapy, cluster I vs II (2x2)", [[7, 11], [6, 125]], '<0.001', 'table 2, derived: N minus yes', N2 + '; columns: yes / no'),
 r("renal recovery at discharge among patients with AKI, cluster I vs II (2x2)", [[2, 12], [44, 18]], '<0.001', 'table 2, derived: AKI patients (14, 62) minus recovered', 'rows: cluster I (14 with AKI) / cluster II (62 with AKI); columns: recovered / not'),
 r("need for mechanical ventilation, cluster I vs II (2x2)", [[18, 0], [87, 44]], '0.002', 'table 2, derived: N minus yes', N2 + '; columns: yes / no'),
 r("discharged home, cluster I vs II (2x2)", [[2, 16], [71, 60]], '0.001', 'table 2, derived: N minus yes', N2 + '; columns: yes / no'),
 r("readmission or death within 30 d of discharge, cluster I vs II (2x2)", [[4, 14], [32, 99]], '>0.999', 'table 2, derived: N minus yes', N2 + '; columns: yes / no'),
]
