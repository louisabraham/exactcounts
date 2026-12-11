P = 'PMC5009707'
M = sent(P, r"ANOVA and Chi-square test were used to investigate if there was any difference")
q = (M + "|a)By Chi-square test", 'methods|table footnote')
Q = {'random_pmc-33-%d' % j: q for j in range(1, 7)}
G = 'groups: control (n=477), low exposure (n=1403), high exposure (n=1428)'
def t1(name, c, p):
    return dict(test_family='contingency_2xk', test_reported="Chi-square test, %s by noise exposure group (2x3)" % name, method_reported='asymptotic',
                counts=c, exact_stat='chisq', reported_p=p, data_source='table 1, exact', notes='rows: no / yes; columns: control, low, high; ' + G, quote=q[0], qloc=q[1])
q2 = sent(P, r"ANOVA and Chi-square test were used to investigate if there was any difference") 
def t2(name, c, p, sig, lv):
    return dict(test_family='contingency_2xk', test_reported="Chi-square test, ESS daytime hypersomnia (normal / hypersomnia) by %s (2x2)" % name, method_reported='asymptotic',
                counts=c, exact_stat='chisq', reported_p=p, reported_significant=sig, data_source='table 2, exact',
                notes='rows: %s; columns: ESS normal / daytime hypersomnia; Table 2 prints only asterisks (* p < 0.05)' % lv,
                quote="a)By Chi-square test", qloc='table footnote')
NEW = [
 t1('regular exercise (no/yes)', [[234, 782, 777], [243, 621, 651]], '0.0398'),
 t1('operation or hospitalization within 1 year (no/yes)', [[446, 1296, 1283], [31, 107, 145]], '0.0123'),
 t2('sex', [[972, 139], [1881, 316]], 'n.s. (no asterisk)', 'false', 'male / female'),
 t2('drinking', [[1776, 279], [1077, 176]], 'n.s. (no asterisk)', 'false', 'drinking no / yes'),
 t2('regular exercise', [[1532, 261], [1321, 194]], 'n.s. (no asterisk)', 'false', 'exercise no / yes'),
 t2('operation or hospitalization within 1 year', [[2625, 400], [228, 55]], '<0.05 (asterisk)', 'true', 'operation no / yes'),
]
