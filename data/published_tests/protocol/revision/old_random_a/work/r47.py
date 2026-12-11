P = 'PMC9008297'
q = sent(P, r"Categorical variables were compared by chi-square test")
Q = {'random_pmc-47-%d' % j: (q, 'methods') for j in range(1, 7)}
NN = 'rows: vitamin D deficient (N=125) / control (N=78); columns: yes / no (derived)'
def r(name, a, b, p):
    return dict(test_family='contingency_2xk', test_reported="Chi-square test, %s, vitamin D deficient vs control (2x2)" % name, method_reported='asymptotic',
                counts=[[a, 125 - a], [b, 78 - b]], exact_stat='chisq', reported_p=p, data_source='table 2, derived', notes=NN, quote=q, qloc='methods')
NEW = [r('date (April-October)', 32, 41, '< 0.001'), r('using vitamin D treatment', 7, 35, '< 0.001')]
