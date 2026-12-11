P = 'PMC6659057'
M = grab(P, r"To search for the connection between categorical variables, a .2 test is used\. If any of the frequencies by categories is lower than expected, Fisher.s exact probability test would be used\.")
Q = {'random_pmc-34-%d' % j: (M, 'methods') for j in range(1, 7)}
T = "Chi-square test or Fisher exact test (Fisher when frequencies lower than expected; not stated which), "
def r(name, c, p, src, notes):
    return dict(test_family='contingency_2xk', test_reported=T + name, method_reported='unspecified', counts=c, exact_stat='chisq', reported_p=p,
                data_source=src, notes=notes, quote=M, qloc='methods')
NEW = [
 r("newborn weight class (<1500, 1500-2500, >2500 g), twin, OHSS vs control (2x3)", [[7, 26, 5], [3, 18, 21]], '0.002', 'table II, exact', 'rows: OHSS / control'),
 r("protocol (antagonists / long agonists), OHSS vs control (2x2)", [[15, 35], [34, 25]], '0.014', 'table III-A, exact', 'rows: OHSS (n=50) / control (n=59); p in the table footnote ("in protocols (p=0.014)")'),
 r("protocol (antagonists / agonists), twin pregnancy, OHSS vs control (2x2)", [[5, 14], [10, 11]], '0.010', 'table III-C, exact', 'rows: OHSS (n=19) / control (n=21); p in the table footnote ("in protocols (p=0.010)")'),
]
