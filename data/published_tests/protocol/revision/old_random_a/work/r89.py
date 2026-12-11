P = 'PMC4860225'
M = sent(P, r"nonparametric tests were used \(Friedman ANOVA, Mann-Whitney U test, Kruskal-Wallis, and Chi2 test\)")
Q = {'random_pmc-89-%d' % j: (M + "|∗∗Chi2 test", 'methods|table footnote') for j in range(1, 7)}
def r(name, a, b, p, tab, extra=''):
    return dict(test_family='contingency_2xk', test_reported="Chi2 test, %s, CAD group vs controls (2x2)" % name, method_reported='asymptotic',
                counts=[[a, 53 - a], [b, 53 - b]], exact_stat='chisq', reported_p=p, data_source='table %d, derived' % tab,
                notes='rows: CAD group (n=53) / controls (n=53); columns: yes / no (derived)' + extra, quote=M + "|∗∗Chi2 test", qloc='methods|table footnote')
NEW = [r('COPD', 6, 0, '0.01', 1), r('familial history of cardiovascular diseases', 40, 29, '0.02', 1), r('aspirin', 53, 7, '<0.00001', 1),
       r('ACEI/ARB', 34, 10, '<0.00001', 1), r('beta-blocker', 29, 12, '0.0007', 1), r('calcium channel blocker', 11, 3, '0.02', 1), r('diuretics', 5, 7, '0.53', 1),
       r('PON1 192 genotype QQ', 32, 31, '0.84', 3), r('PON1 192 genotype QR', 17, 18, '0.83', 3), r('PON1 192 genotype RR', 4, 4, '1.0', 3),
       r('PON1 192R allele carriers', 21, 22, '0.84', 3), r('PON1 55 genotype LL', 14, 18, '0.39', 3, '; 14 printed as 24.6%, 14 of 53 is 26.4%'),
       r('PON1 55 genotype LM', 31, 18, '0.01', 3), r('PON1 55 genotype MM', 8, 17, '0.039', 3)]
