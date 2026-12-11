P = 'PMC9716618'
M = sent(P, r"was assessed according to the Hardy.Weinberg equilibrium \(HWE\) and the chi-square test")
q = (M + "|χ2", 'methods|table header')
Q = {'random_pmc-51-5': q, 'random_pmc-51-6': q}
NEW = [
 dict(test_family='contingency_2xk', test_reported='Chi-square test, TCF4 rs9951150 genotype (AA/AG/GG) by sex, ASD children (2x3)', method_reported='asymptotic',
      counts=[[21, 31, 16], [11, 13, 4]], exact_stat='chisq', reported_statistic='X2=1.24', reported_p='0.539', data_source='table 5, exact', notes='rows: male / female', quote=q[0], qloc=q[1]),
 dict(test_family='contingency_2xk', test_reported='Chi-square test, TCF4 rs9951150 genotype by sex, controls (2x3)', method_reported='asymptotic',
      counts=[[24, 12, 10], [44, 20, 8]], exact_stat='chisq', reported_statistic='X2=2.50', reported_p='0.287', data_source='table 5, exact', notes='rows: male / female', quote=q[0], qloc=q[1]),
]
