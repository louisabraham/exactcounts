P = 'PMC9137065'
M = sent(P, r"The difference between qualitative variables was compared by chi-square test \(or McNemar\)")
Q = {'random_pmc-77-%d' % j: (M, 'methods') for j in range(1, 7)}
NN = 'rows: first / second group; columns: cases / non-cases (derived n/N); the n/N denominators of Table 2 are not consistent between rows'
NEW = [
 dict(test_family='contingency_2xk', test_reported='Chi-square test, prevalence of functional constipation, rural vs urban (2x2)', method_reported='asymptotic',
      counts=[[9, 320], [37, 1145]], exact_stat='chisq', reported_p='0.114', data_source='table 2, derived: N minus n', notes=NN + '; rural 9/329 is the 0-6 months group, urban 37/1182 is all ages', quote=M, qloc='methods'),
 dict(test_family='contingency_2xk', test_reported="Chi-square test (methods; the table footnote marks the asterisk as Student's t-test), prevalence of functional constipation, male vs female (2x2)", method_reported='asymptotic',
      counts=[[32, 797], [14, 668]], exact_stat='chisq', reported_p='0.003', data_source='table 2, derived: N minus n', notes=NN, quote=M + "|*Student’s t-test p < 0.05", qloc='methods|table footnote'),
]
