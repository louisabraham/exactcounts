P = 'PMC8279268'
q = sent(P, r"Chi-square \(.2\) test was used to assess the associations")
Q = {'random_pmc-65-%d' % j: (q, 'methods') for j in range(1, 7)}
def r(name, c, p):
    return dict(test_family='contingency_2xk', test_reported="Chi-square test, satisfactory birth preparedness and complication readiness by %s (2x2)" % name,
                method_reported='asymptotic', counts=c, exact_stat='chisq', reported_p=p, data_source='table 4, exact',
                notes='rows: two levels of the factor; columns: satisfactory BPCR yes / no; p printed next to the OR', quote=q, qloc='methods')
NEW = [r('parity >1 vs 0 or 1', [[118, 64], [81, 82]], '.004'), r('history of obstetric complications yes vs no', [[97, 63], [103, 90]], '.171'),
       r('ANC attendance yes vs no', [[197, 134], [3, 19]], '<.001'), r('number of ANC visits >2 vs 1 or 2', [[152, 58], [45, 76]], '<.001')]
