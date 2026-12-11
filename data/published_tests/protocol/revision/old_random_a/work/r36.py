P = 'PMC12193234'
C = sent(P, r"between the injured and non-injured groups within the cycling, field hockey, and all athletes. groups, .2 was also used")
F = grab(P, r"To evaluate dominant \(AA\+AG vs\. GG\) and recessive \(AA vs\. AG\+GG\) models within the injured and non-injured groups, Fisher.s exact test was applied[^.]*\.")
Q = {'random_pmc-36-2': (F, 'methods'), 'random_pmc-36-3': (F, 'methods'), 'random_pmc-36-4': (C, 'methods'),
     'random_pmc-36-5': (F, 'methods'), 'random_pmc-36-6': (F, 'methods')}
NEW = [
 dict(test_family='contingency_2xk', test_reported='Chi-square test, genotypes AA/AG/GG, injured vs non-injured, all athletes (2x3)', method_reported='asymptotic',
      counts=[[2, 9, 1], [8, 16, 6]], exact_stat='chisq', reported_statistic='X2=1.73', reported_p='0.41', data_source='table 2, exact', notes='rows: injured (n=12) / non-injured (n=30)', quote=C, qloc='methods'),
 dict(test_family='contingency_2xk', test_reported='Fisher exact test, dominant model (AA+AG vs GG), injured vs non-injured, all athletes', method_reported='exact',
      counts=[[11, 1], [24, 6]], exact_stat='prob', reported_p='0.65', data_source='table 2, derived', notes='rows: injured / non-injured', quote=F, qloc='methods'),
 dict(test_family='contingency_2xk', test_reported='Fisher exact test, recessive model (AA vs AG+GG), injured vs non-injured, all athletes', method_reported='exact',
      counts=[[2, 10], [8, 22]], exact_stat='prob', reported_p='0.69', data_source='table 2, derived', notes='rows: injured / non-injured', quote=F, qloc='methods'),
]
