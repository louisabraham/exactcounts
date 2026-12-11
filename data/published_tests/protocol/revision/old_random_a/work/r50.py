P = 'PMC10477802'
q = sent(P, r"Fisher.s exact test was used to assess the association between two categories")
Q = {'random_pmc-50-%d' % j: (q, 'methods') for j in range(1, 7)}
def r(name, c, p, notes):
    return dict(test_family='contingency_2xk', test_reported="Fisher exact test, %s by anti-HBs non-reactive vs reactive (%dx2)" % (name, len(c)), method_reported='exact',
                counts=c, exact_stat='prob', reported_p=p, data_source='table 3, exact', notes=notes + '; columns: non-reactive / reactive', quote=q, qloc='methods')
NEW = [r('sex', [[58, 33], [46, 65]], '0.002', 'rows: male / female'),
       r('cause of renal failure (4 causes)', [[64, 54], [2, 4], [36, 68], [2, 2]], '0.719',
         'rows: hypertension, diabetes, hypertension+diabetes, hypertension+IHD; the hypertension+diabetes row prints 36 (48.6) and 68 (51.4), but the group has 74 patients (51.4% of 74 = 38) and the reactive column sums to 128, not 98; copied as printed'),
       r('frequency of hemodialysis (2 or 3 per week)', [[21, 23], [83, 75]], '0.612', 'rows: 2 / 3 times per week'),
       r('time since starting dialysis (0-5, >5 years)', [[59, 49], [45, 49]], '0.397', 'rows: 0-5 / >5 years')]
