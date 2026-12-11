P = 'PMC8569010'
A = sent(P, r"using chi-square and Kruskal-Wallis tests as appropriate")
Q = {'random_pmc-22-%d' % j: (A, 'abstract') for j in range(1, 7)}
NN = 'rows: fracture cohort (N=21) / non-fracture cohort (N=1752); columns: yes / no (derived N minus yes)'
def r(name, a, b, p, tab=2):
    return dict(test_family='contingency_2xk', test_reported="Chi-square test, %s, intraoperative fracture vs no fracture (2x2)" % name, method_reported='asymptotic',
                counts=[[a, 21 - a], [b, 1752 - b]], exact_stat='chisq', reported_p=p, data_source='table %d, derived' % tab, notes=NN, quote=A, qloc='abstract')
NEW = [r('chronic anemia', 1, 175, '.43'), r('rheumatoid arthritis', 2, 160, '.95'), r('CHF', 2, 85, '.32'), r('COPD', 2, 337, '.26'),
       r('diabetes', 4, 253, '.55'), r('hypothyroidism', 4, 251, '.54'), r('liver disease', 2, 44, '.04'), r('renal failure', 2, 157, '.93'),
       r('electrolyte disorder', 3, 99, '.09'), r('discharge location SNF/rehab', 4, 192, '.24', 3), r('90-day readmission', 2, 60, '.13', 3)]
