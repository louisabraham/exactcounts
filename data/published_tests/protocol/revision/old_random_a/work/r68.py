P = 'PMC11462505'
M = sent(P, r"Categorical variables were analyzed using Pearson.s .² test or Fisher.s exact test")
QC = (M + "|cPearson's χ2 test", 'methods|table footnote')
QF = (M + "|dFisher's exact test", 'methods|table footnote')
Q = {'random_pmc-68-1': QC, 'random_pmc-68-2': QF, 'random_pmc-68-3': QF, 'random_pmc-68-4': QF, 'random_pmc-68-5': QF, 'random_pmc-68-6': QC}
NN = 'rows: vasospasm (n=16) / no vasospasm (n=20); columns: yes / no (derived)'
def r(t, m, name, a, b, p, q):
    return dict(test_family='contingency_2xk', test_reported="%s, %s, vasospasm vs no vasospasm (2x2)" % (t, name), method_reported=m,
                counts=[[a, 16 - a], [b, 20 - b]], exact_stat='chisq' if m == 'asymptotic' else 'prob', reported_p=p, data_source='table I, derived', notes=NN, quote=q[0], qloc=q[1])
NEW = [r('Pearson chi-square test', 'asymptotic', 'new seizures', 5, 8, '0.59', QC),
       r('Fisher exact test', 'exact', 'aneurysm size <7 mm', 15, 10, '0.01', QF),
       r('Fisher exact test', 'exact', 'aneurysm size 7-10 mm', 1, 7, '0.05', QF),
       r('Fisher exact test', 'exact', 'aneurysm size >10 mm', 0, 3, '0.24', QF)]
