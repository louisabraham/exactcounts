P = 'PMC3606964'
M = sent(P, r"For the univariate analysis of associations the Fisher-Test was applied for binary and nominable variables")
Q = {'random_pmc-81-%d' % j: (M, 'methods') for j in range(1, 7)}
Q['random_pmc-81-2'] = (M, 'methods', '', '', 'p 0.0015 is the Table 4 value; Table 2 prints 0.012, the Bonferroni-corrected value of Table 4')
Q['random_pmc-81-4'] = (M, 'methods', '', '', 'p 0.0002 is the Table 4 value; Table 2 prints 0.002, the Bonferroni-corrected value of Table 4')
NN = 'Table 2 counts with the uncorrected p of Table 4 (univariate analysis); groups of Table 4 assumed the same as Table 2; rows: analgesic overuse (n=138) / no overuse (n=40); columns: yes / no'
NEW = [
 dict(test_family='contingency_2xk', test_reported='Fisher exact test, accident, univariate analysis of factors (Table 4)', method_reported='exact', counts=[[43, 95], [11, 29]],
      exact_stat='prob', reported_p='0.70', data_source='table 2 counts (derived); p from table 4', notes=NN, quote=M, qloc='methods'),
 dict(test_family='contingency_2xk', test_reported='Fisher exact test, anxiety, univariate analysis of factors (Table 4)', method_reported='exact', counts=[[18, 120], [4, 36]],
      exact_stat='prob', reported_p='0.79', data_source='table 2 counts (derived); p from table 4', notes=NN, quote=M, qloc='methods'),
]
